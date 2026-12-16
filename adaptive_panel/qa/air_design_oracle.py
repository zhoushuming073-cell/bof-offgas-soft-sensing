#!/usr/bin/env python3
"""Independent audit of the 24-week finite-panel design, no Bellman recursion.

Enumerate binary words through the latest possible contributing position
L=h+k-1. Directly draw all sampled-prefix masks. Positions after L influence
the event only through the counts of favorable and adverse sampled suffix
items. For c>0 a contributing prefix must have a sampled positive later
than the h-th omitted item and fewer than r(a) earlier sampled items.
For c=0 only D-first orders are possible (ties are strict non-breaches),
and every a>=r(a) is inactive. The full small-n quadratic witness check in
independent_oracle.py validates the event reduction separately.
"""
from itertools import combinations, combinations_with_replacement
from math import comb
from collections import Counter
from fractions import Fraction
import json

def profiles(n,k,h):
    L=h+k-1
    if L>16:
        raise ValueError("Review oracle limited to a prefix of 16; use the DP at scale")
    # Scan all prefix sampling arrangements directly. The tuple suffix_mask
    # marks selected positions strictly after the h-th omitted element.
    subs=[]
    for b in range(k+1):
        for I in combinations(range(L),b):
            M=sum(1<<i for i in I)
            unselected=[j for j in range(L) if not M>>j&1]
            if len(unselected)<h:
                continue
            j=unselected[h-1]
            t=sum(i<j for i in I)
            subs.append((b,M,t,M & ~((1<<(j+1))-1)))
    for D in range(1<<L):
        # sample prefix: b sampled, a adverse sampled, t before the cut;
        # g flag indicates a sampled positive still in the prefix after cut
        hist=Counter((b,(D&M).bit_count(),t,bool(later & ~D)) for b,M,t,later in subs)
        for q in range(n-L+1):
            W=[[0]*k for _ in range(k)]
            for (b,a,t,g),freq in hist.items():
                for s in range(max(0,k-b-(n-L-q)), min(k-b,q)+1):
                    if g or s<k-b:
                        W[a+s][t]+=freq*comb(q,s)*comb(n-L-q,k-b-s)
            word=''.join('D' if D>>i&1 else 'P' for i in range(L))+'D'*q+'P'*(n-L-q)
            yield word,W

def optimize(n,k,h):
    maps=list(combinations_with_replacement(range(1,k+1),k))
    best={r:-1 for r in maps}
    zero={r:-1 for r in maps}
    words={}
    for w,W in profiles(n,k,h):
        costs=[[sum(row[:j]) for j in range(k+1)] for row in W]
        D_first='PD' not in w
        for r in maps:
            value=sum(costs[a][j] for a,j in enumerate(r))
            if value>best[r]:
                best[r],words[r]=value,w
            if D_first:
                z=sum(costs[a][j] for a,j in enumerate(r) if j>a)
                zero[r]=max(zero[r],z)
    return best,zero,words

def audit():
    n,k=24,4
    N=comb(n,k)
    h=next(t for t in range(1,n-k+1) if comb(n-t,k)*5<=N)
    counts,zeros,words=optimize(n,k,h)
    c_any,_,_=optimize(n,k,1)
    admissible=[r for r in counts if 5*counts[r]<=N]
    choice=max(admissible,key=lambda r:(sum(r),r))
    fixed=max(r for r in admissible if len(set(r))==1)
    return dict(n=n,k=k,h=h,denominator=N,prior_bound=comb(n-h+1,k),
                feasible=len(admissible),maps=len(counts),
                selected=choice,adjacent_fixed=fixed,
                maxima={''.join(map(str,r)):dict(
                    tail=counts[r],zero=zeros[r],any=c_any[r],
                    witness=words[r]) for r in counts})

if __name__=='__main__':
    print(json.dumps(audit(),indent=2))

