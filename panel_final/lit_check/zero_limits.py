#!/usr/bin/env python3
"""Zero-limit independent check. All variable arithmetic is rational/integer.
No reference code, simulated data, or network needed; examples are constructive.
"""
from itertools import combinations, product
from math import comb
from fractions import Fraction as F
from functools import lru_cache
import json

def at(n,k,h,d,a,b):
    """D-first positive-limit count for composition a, assigned rank b."""
    if not b: return 0
    M=h+b-1
    if d>=M:
        return comb(n-d,k-a)*sum(comb(M,u)*comb(d-M,a-u)
                for u in range(min(a,b-1)+1))
    return comb(d,a)*sum(comb(M-d,v)*comb(n-M,k-a-v)
                for v in range(min(b-a-1,k-a)+1))

def closed(n,k,h,d,r):
    both=[at(n,k,h,d,a,b) for a,b in enumerate(r)]
    zero=sum(v for a,v in enumerate(both) if a<r[a])
    right=sum(both)
    assert (right>zero)==any(1<=b<=a and h+a<=d<=n-k+a
                             for a,b in enumerate(r))
    return zero,right

def witness(n,d):
    # Q=1; u=(1,1); response residuals e=(theta+sd,theta-sd)
    ps=[]
    z=F(1,4)
    for _ in range(n-d):
        ps.append(z)
        z=z*z/64
    ps.reverse()
    phis=[(-F(i+1,d+1),F(0)) for i in range(d)] + [(x,F(0)) for x in ps]
    return phis,(ps[0]**2 if ps else F(1))/64

def hist(panel,k,eps):
    """Numerators by a,b,h at c=(2*eps/(1-eps^2))^2.
    Direct fit via maximum-regret right derivatives at EACH omitted cap;
    no sign-order formula nor DP used. eps supplied in [0, 1).
    """
    n=len(panel)
    g=(1+eps**2)/(1-eps**2) # sqrt(1+c)
    rho=2*eps/(1-eps**2)    # sqrt(c)
    assert g*g==1+rho*rho
    caps=[]
    for th,sd in panel:
        assert not (th and sd)
        cp=th+abs(th)*g if th else sd*rho
        caps.append(min(F(1),cp))
    slopes=[v[0] for v in panel]
    fit=[]
    for x in caps:
        vals=[]
        for th in slopes:
            v=max(F(0),min(th,F(1)))
            vals.append(((x-th)**2-(v-th)**2,x-th))
        fit.append(vals)
    out=[[[0]*(n-k) for b in range(k+1)] for a in range(k)]
    for C in combinations(range(n),k):
        a=sum(slopes[i]<=0 for i in C)
        if a==k: continue
        arr=sorted(caps[i] for i in C)
        cnt=[0]*k
        for i,cp in enumerate(caps):
            if i in C or cp==1: continue
            # max over (value,slope) chooses largest slope among active terms
            if max(fit[i][j] for j in C)[1]>=0: continue
            for b,x in enumerate(arr):
                if x>cp: cnt[b]+=1
        for b,m in enumerate(cnt,1):
            for hh in range(m): out[a][b][hh]+=1
    return out

def check():
    closed_matches=tie_bounds=0
    for n in range(2,8):
        for d in range(n+1):
            panel,eps=witness(n,d)
            # Extra examples may have permanent zero caps or zero initial
            # derivative with nonzero baseline error, and repeated signs/caps.
            edge=[(F(0),F(0)) if i%3==0 else (F(0),F(1,2)) if i%3==1
                  else (-F(1,2),F(0)) for i in range(d)]+[(F(1,8),F(0))]*(n-d)
            for k in range(1,min(n-1,4)+1):
                H0,Hp=hist(panel,k,F(0)),hist(panel,k,eps)
                E0,Ep=hist(edge,k,F(0)),hist(edge,k,F(1,10000))
                for h in range(1,n-k+1):
                    rows=[[at(n,k,h,d,a,b) for b in range(k+1)] for a in range(k)]
                    for a in range(k):
                        for b in range(k+1):
                            v=rows[a][b]
                            assert H0[a][b][h-1]==(v if a<b else 0)
                            assert Hp[a][b][h-1]==v
                            assert E0[a][b][h-1]<=(v if a<b else 0)
                            assert Ep[a][b][h-1]<=v
                            tie_bounds+=1
                    for r in product(range(k+1),repeat=k):
                        u=sum(rows[a][b] for a,b in enumerate(r))
                        z=sum(rows[a][b] for a,b in enumerate(r) if a<b)
                        assert (u>z)==any(1<=b<=a and h+a<=d<=n-k+a for a,b in enumerate(r))
                        closed_matches+=1
    # Separate count-only check of tight upper bound for c>0 at k=4:
    # first h D and next P suffice for this single step. j is D after h+1.
    n,k,h=24,4,8
    r=(1,1,1,2)
    data=[closed(n,k,h,d,r) for d in range(n+1)]
    mx=[max(v[i] for v in data) for i in (0,1)]
    dmax=[[d for d,v in enumerate(data) if v[i]==mx[i]] for i in (0,1)]
    L=n-h-1
    jcounts=[comb(n-h,k)-comb(j,k)+h*comb(j,2)*(L-j) for j in range(L+1)]
    nums=mx+[max(jcounts)]
    assert nums==[1820,3338,3422]
    print(json.dumps(dict(
        exact_witness_pairs_and_extra_ties_n_2_to_7_k_up_to_4_per_composition=tie_bounds,
        strict_gap_criteria_all_maps_for_these_panels=closed_matches,
        example_24_4_8_1112=dict(
            denominator=comb(n,k),counts_at_zero_fixed_panel_right_and_freely_reoptimized=nums,
            percent=[100*x/comb(n,k) for x in nums],argmax_d_at_zero_and_fixed_panel_right=dmax,
            all_d_zero_and_fixed_panel_right=data,
            maximizing_j_freely_reoptimized=jcounts.index(max(jcounts)))),indent=2))

if __name__=='__main__': check()

