#!/usr/bin/env python3
"""When does a monotone sign-adjusted table pay the full largest-rank cost?"""
from independent_oracle import law, rank_tail
from itertools import combinations_with_replacement
from collections import Counter
import json

def ceiling(n,k,r,h,zero):
    b=max(r)
    if b==0:
        return True
    cutoff=max(0, k+h+(b if zero else k)-n-1)
    return all(r[max(t,cutoff)]>t for t in range(b))

def check(N=9, max_k=5):
    out=Counter()
    witness=None
    border=None
    for n in range(2,N+1):
        for k in range(1,min(max_k+1,n)):
            for zero in (False,True):
                T=law(n,k,zero)
                for v in combinations_with_replacement(range(k+1),k):
                    best=[max(sum(t[a][r][h] for a,r in enumerate(v)) for t in T.values())
                          for h in range(n-k)]
                    for h,x in enumerate(best,1):
                        b=max(v)
                        top=rank_tail(n,k,b,h)
                        claim=ceiling(n,k,v,h,zero)
                        assert x<=top and claim==(x==top),(n,k,v,h,zero,x,top)
                        out['zero' if zero else 'positive']+=1
                        if b and not zero:
                            win=max(sum(L[a][r][h-1] for a,r in enumerate(v))
                                    for w,L in T.items() if w[:h]=='D'*h and
                                    'PD' not in w[h+b-1:])
                            assert win==x
                            out['short_word_reduction']+=1
                        if claim and b:
                            d=h+(b if zero else k)-1
                            word='D'*d+'P'*(n-d)
                            actual=sum(T[word][a][r][h-1] for a,r in enumerate(v))
                            assert actual==top
                            out['full_price']+=1
                        if not zero and claim and not ceiling(n,k,v,h,True) and not witness:
                            witness=(n,k,v,h,x)
                        if not zero and claim and h>1 and not ceiling(n,k,v,h-1,False) and min(v)>0 and not border:
                            border=(n,k,v,h,best[h-2],rank_tail(n,k,b,h-1),x)
    return dict(checks=dict(out),regime_example=witness,tail_example=border)

if __name__=='__main__':
    print(json.dumps(check(),indent=2))
