#!/usr/bin/env python3
"""Supplementary stress tests: uniform relaxation, count conditioning and
a distinct (clipped average-gain) selector on different geometric panels."""
from independent_oracle import law, rank_tail, C, orders
from itertools import combinations
from collections import Counter
from math import comb
import json

def price(limit=8):
    checks=Counter()
    for n in range(3,limit+1):
        for k in range(2,n):
            tables=law(n,k)
            for h in range(1,n-k+1):
                for b in range(1,k):
                    for d in range(k):
                        # Minimal single-branch relaxation, all other active
                        # ranks still b. Increasing any further rank is monotone.
                        u,v=min(d,b),max(d-b,0)
                        j=h+b
                        word='D'*u+'P'*(j-u)+'D'*v+'P'*(n-j-v)
                        T=tables[word]
                        base=rank_tail(n,k,b,h)
                        assert sum(A[b][h-1] for A in T)==base
                        extra=C(j-1-u,b-u)*C(n-j-v,k-b-v)
                        assert T[d][b+1][h-1]-T[d][b][h-1] >= extra >= 1
                        checks['free_relaxation_rejected']+=1
    return checks

def given_count(limit=8):
    checks=Counter()
    for n in range(2,limit+1):
        for k in range(1,n):
            for zero in (False,True):
                for a in range(k):
                    d=n-k+a
                    T=law(n,k,zero)['D'*d+'P'*(n-d)]
                    for r in range(a+1,k+1):
                        assert T[a][r]==[comb(d,a)]*(n-k)
                        checks['conditional_one']+=1
    return checks

def pooled(limit=8):
    checks=Counter()
    for n in range(2,limit+1):
        base=4*n
        scale=3*base**n
        for k in range(1,n):
            for zero in (False,True):
                for d in range(n+1):
                    for word in orders(n,d,zero):
                        A=[0 if z=='D' else base**i for i,z in enumerate(word)]
                        s=[2*u for u in A] if zero else [3*base**i for i in range(n)]
                        cB=[s[i]*(s[i]-2*A[i]) for i in range(n)]
                        assert zero or all(100*v>=a*a for a,v in zip(A,cB))
                        assert max(s)<scale
                        for sub in combinations(range(n),k):
                            hold=[i for i in range(n) if i not in sub]
                            pos=[i for i in sub if A[i]>0]
                            # scaled by k*scale; exact mean, not midpoint.
                            mean=sum(A[i] for i in sub)
                            for r,j in enumerate(sub,1):
                                x=min(mean,k*s[j])
                                v=sum(x*(x-2*k*A[i])>k*k*cB[i] for i in hold)
                                expected=0 if not pos or (zero and k-len(pos)>=r) else (
                                    sum(i<min(j,pos[-1]) for i in hold))
                                assert v==expected
                                checks['pooled_selector']+=1
    return checks

if __name__=='__main__':
    print(json.dumps(dict(price()+given_count()+pooled()),indent=2))

