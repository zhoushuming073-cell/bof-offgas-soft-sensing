#!/usr/bin/env python3
"""Acceptance harness: check an external sharp() against the independent oracle.

Run inside the project with PYTHONPATH pointing at the candidate source directory.
Default: imports only the production top-level certifier (--reference: dual solver).
"""
from itertools import product,combinations
from fractions import Fraction
from math import comb
from collections import Counter
import json
from independent_oracle import law
from air_design_oracle import audit as design_audit

def evaluate_small(sharp, limit=6, conditioned=False):
    stats=Counter()
    for n in range(2,limit+1):
        for k in range(1,n):
            N=comb(n,k)
            for zero in (False,True):
                tables=law(n,k,zero)
                for ii,policy in enumerate(product(range(k+1),repeat=k)):
                    outcomes={}
                    for w,T in tables.items():
                        tails=tuple(sum(T[a][r][h] for a,r in enumerate(policy))
                                    for h in range(n-k))
                        outcomes[w]=tails+(sum(tails),)
                    for hh in range(n-k+1):
                        avg=hh==n-k
                        args={'mean':True} if avg else {'h':hh+1}
                        den=N*(n-k if avg else 1)
                        popcases=[None]+(list(range(n+1)) if n<=5 or ii%127==0 else [])
                        for d in popcases:
                            x=sharp(n,k,policy,d=d,zero=zero,**args)
                            expected=max(v[hh] for w,v in outcomes.items()
                                         if d is None or w.count('D')==d)
                            assert x.count==expected and x.total==den,(n,k,policy,zero,d,hh,x,expected,den)
                            assert len(x.word)==n and x.word.count('D')==x.d
                            assert d is None or x.d==d
                            assert x.word in outcomes and outcomes[x.word][hh]==x.count
                            stats['means' if avg else 'tails']+=1
                        if not conditioned or (n>4 and ii%127):
                            continue
                        for obs in range(k+1):
                            scores={}
                            for word,T in tables.items():
                                d=word.count('D')
                                ways=comb(d,obs)*comb(n-d,k-obs)
                                if ways:
                                    row=T[obs][policy[obs] if obs<k else 0]
                                    count=sum(row) if avg else row[hh]
                                    scores[word]=Fraction(count,ways*(n-k if avg else 1))
                            z=sharp(n,k,policy,zero=zero,observed=obs,**args)
                            assert Fraction(z.count,z.total)==max(scores.values()),(n,k,policy,zero,hh,obs,z)
                            assert scores[z.word]==max(scores.values())
                            stats['conditioned']+=1
    return dict(stats)

def explicit(n,k,policy,w,h,zero):
    # Direct integer moment comparisons on the individual returned word.
    assert set(w)<=set('DP') and len(w)==n
    if zero: assert 'PD' not in w
    A=[8**i if z=='P' else 0 for i,z in enumerate(w)]
    s=[2*u for u in A] if zero else [3*8**i for i in range(n)]
    cB=[s[i]*(s[i]-2*A[i]) for i in range(n)]
    samples=0
    for C in combinations(range(n),k):
        a=sum(w[i]=='D' for i in C)
        if a==k or not policy[a]: continue
        t2=min(A[i] for i in C)+max(A[i] for i in C)
        x=min(t2,2*s[C[policy[a]-1]])
        v=sum(x*(x-2*2*A[i])>4*cB[i] for i in range(n) if i not in C)
        samples+=int(v>=h)
    return samples

def evaluate_air(sharp,all_witnesses=False):
    result=design_audit()
    n,k=24,4
    stats=Counter()
    for digits,m in result['maxima'].items():
        policy=tuple(map(int,digits))
        for key,h,zero in (('tail',8,False),('any',1,False),('zero',8,True)):
            x=sharp(n,k,policy,h=h,zero=zero)
            assert (x.count,x.total)==(m[key],10626),(digits,key,x,m)
            stats['air_certificates']+=1
            if all_witnesses or digits in ('1111','1112','1234','4444'):
                assert explicit(n,k,policy,x.word,h,zero)==x.count
                stats['air_direct_replays']+=1
    return dict(stats)

if __name__=='__main__':
    import sys
    if '--reference' in sys.argv:
        from dual_certificate import sharp
    else:
        from certificate import sharp
    print(json.dumps({'small':evaluate_small(sharp,conditioned=True),
                      'air':evaluate_air(sharp,all_witnesses=True)},indent=2))

