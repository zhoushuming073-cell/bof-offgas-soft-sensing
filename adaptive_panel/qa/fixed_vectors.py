"""Exact arithmetic checks of fixed-prediction sharpness and cost ordering.

Independent derivative check adapted from the round-two reviewer. It makes
no calls to the fitted action implementation or to the signed-order DP.
"""
from collections import Counter
from fractions import Fraction as F
from itertools import combinations
from math import comb
from pathlib import Path
import json
import sys

sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from recovery import ceiling_rows, inverse


def fixed_prediction_check():
    q=[1,23,5,4,9,3]
    n=len(q)
    checks=Counter()
    for c in [0,3]:
        beta,gamma=(F(1),F(2 if not c else 3))
        s=[F(1,2)]*n
        for i in range(n-2,-1,-1):
            s[i]=s[i+1]**2/(4*gamma**2*max(q)*(1+2/beta)+1)
        for d in range(n+1):
            sign_choices=[tuple(range(d))] if c==0 else combinations(range(n),d)
            for Ds in sign_choices:
                caps=[F(0) if i in Ds and not c else s[i] for i in range(n)]
                # A_i/Q_i for e_i=theta_i u_i, even with only one fixed u per unit.
                theta=[(-s[i]/beta if c else F(-1)) if i in Ds else s[i]/gamma
                       for i in range(n)]
                v=[max(F(0),e) for e in theta]
                for i in range(n):
                    assert caps[i]**2-2*theta[i]*caps[i]==c*theta[i]**2
                    assert (theta[i]<0)==(i in Ds)
                for k in range(1,n):
                    for C in combinations(range(n),k):
                        a=sum(i in Ds for i in C)
                        sampled=sorted(caps[i] for i in C)
                        for U in range(n):
                            if U in C: continue
                            x=caps[U]
                            t=sum(i<U for i in C)
                            terms={i:q[i]*((x-theta[i])**2-(v[i]-theta[i])**2) for i in C}
                            active=max(terms.values())
                            crosses=all(theta[i]>x for i in C if terms[i]==active)
                            for r in range(k+1):
                                event=(t<r and any(i>U and i not in Ds for i in C)
                                       and (c>0 or a<r))
                                actual=r>0 and crosses and sampled[r-1]>x
                                assert actual==event
                                checks['positive' if c else 'zero']+=1
    return dict(checks)


def cost_checks():
    """Compare the expensive-set shortcut against all subsets, including ties."""
    tested=0
    for n in range(3,9):
        costs=[(i*5+2*n)%7 for i in range(n)]
        for k in range(1,n):
            draws=list(combinations(range(n),k))
            W=[sum(costs[i] for i in C) for C in draws]
            for h in range(1,n-k+1):
                for b in range(1,k+1):
                    big=list(combinations(range(n),h+b-1))
                    worst=[0]*(max(W)+1)
                    for H in big:
                        hit=Counter(w for w,C in zip(W,draws) if len(set(H)&set(C))<b)
                        v=0
                        for i in range(len(worst)):
                            v+=hit[i]
                            worst[i]=max(worst[i],v)
                    for t in ceiling_rows(costs,k,h,b):
                        assert t['hits']==worst[t['limit']]
                        assert t['count']==sum(w<=t['limit'] for w in W)
                        tested+=1
    for h,k in [(1,20),(2,13),(4,8),(8,4)]:
        val=inverse(24,h,F(1,5))
        assert val['k']==k and val['risk']<=F(1,5)<val['previous']
    return tested


if __name__=='__main__':
    if not __debug__: raise SystemExit('Run without -O')
    out=fixed_prediction_check()
    out['ceilings']=cost_checks()
    print(json.dumps(out,indent=2))
