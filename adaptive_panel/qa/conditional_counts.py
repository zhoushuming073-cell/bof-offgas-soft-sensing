#!/usr/bin/env python3
"""Conditional sign-count QA: exact middle regime and a boundary-only counterexample."""
from independent_oracle import law,rank_tail,C
from itertools import combinations
from fractions import Fraction as F
from collections import Counter
from math import comb
import json

def check(maxn=9):
    stats=Counter()
    for n in range(3,maxn+1):
        for k in range(2,n):
            m=n-k
            L=law(n,k)
            for a in range(1,k):
                p=k-a
                q=min(a,p)
                for r in range(1,q+1):
                    D=a+m if a<=p else a
                    w=('D'*(a+m)+'P'*p) if a<=p else ('P'*(p+m)+'D'*a)
                    denom=C(D,a)*C(n-D,p)
                    assert denom==C(q+m,q)
                    counts=[rank_tail(q+m,q,r,h) for h in range(1,m+1)]
                    assert L[w][a][r]==counts
                    assert F(sum(counts),denom*m)==F(r,q+1)
                    stats['attained_tail_checks']+=m
                    for order,t in L.items():
                        ways=C(order.count('D'),a)*C(order.count('P'),p)
                        if not ways:continue
                        assert all(denom*v<=ways*hi for v,hi in zip(t[a][r],counts))
                        stats['word_tail_checks']+=m
    return dict(stats)

def example():
    # n=20 k=18 a=17 p=1 h=1 r=8. For a given order, choose the TWO omitted
    # positions; a valid complement omits exactly d−17 D. No production call.
    n,k,a,r=20,18,17,8
    scores={}
    for d in (17,18,19):
        outcomes=[]
        for pos in combinations(range(n),n-d):
            w=''.join('P' if i in pos else 'D' for i in range(n))
            A=[8**i if i in pos else 0 for i in range(n)]
            s=[3*8**i for i in range(n)]
            cB=[u*(u-2*v) for u,v in zip(s,A)]
            score=ways=0
            for hold in combinations(range(n),2):
                if sum(w[i]=='D' for i in hold)!=d-a:continue
                ways+=1
                cal=[i for i in range(n) if i not in hold]
                x=min(max(A[i] for i in cal),2*s[cal[r-1]])
                score+=int(any(x*(x-4*A[i])>4*cB[i] for i in hold))
            assert ways==comb(d,a)*(n-d)
            outcomes.append((F(score,ways),w))
        scores[d]=max(outcomes)
    assert scores[18][0]==F(25,36)>max(scores[17][0],scores[19][0])
    assert scores[17][0]==F(2,3) and scores[19][0]==F(116,171)
    return {d:(str(x),w) for d,(x,w) in scores.items()}

if __name__=='__main__':
    print(json.dumps(dict(regime=check(),counterexample=example()),indent=2))

