#!/usr/bin/env python3
"""Exact post-lock LP proof: randomized positive monotone policies on n=24.
No estimated quantities or external LP package are required to check the result.
Run with Python>=3.9, assertions enabled, in a standalone directory.
"""
from itertools import combinations, combinations_with_replacement, product
from math import comb
from fractions import Fraction as F

def words(n,k,h):
    L=n-h-k+1
    return ["D"*h+''.join(bits)+"D"*j+"P"*(L-j)
            for bits in product("DP",repeat=k-1) for j in range(L+1)]

def counts(w,k,h,policies):
    n=len(w)
    # Exact geometric panel cB, integer action comparison, mask cut.
    A=[8**i if char=="P" else 0 for i,char in enumerate(w)]
    s=[3*8**i for i in range(n)]
    cB=[x*(x-2*a) for a,x in zip(A,s)]
    out=[[0]*(k+1) for _ in range(k+1)]
    for cal in combinations(range(n),k):
        a=sum(w[i]=="D" for i in cal)
        if a==k:continue
        # h-th unselected position by scanning k selected positions.
        j=h-1
        for i in cal:
            if i>j:break
            j+=1
        mm=min(A[i] for i in cal)+max(A[i] for i in cal)
        for r,i in enumerate(cal,1):
            u=min(mm,2*s[i])
            out[a][r]+=u*(u-4*A[j])>4*cB[j]
    return [sum(out[a][r] for a,r in enumerate(p)) for p in policies]

def design(n,k,h):
    policies=list(combinations_with_replacement(range(1,k+1),k))
    W=words(n,k,h)
    rows=[counts(w,k,h,policies) for w in W]
    return policies,W,rows

def audit():
    n,k,h=24,4,8
    V,W,X=design(n,k,h)
    if not __debug__: raise RuntimeError("require assertions enabled")
    N=comb(n,k)
    target=F(N,5)
    supp=[V.index(tuple(map(int,d))) for d in ('1111','1112','4444')]
    dualwords=['D'*8+'P'+'D'*j+'P'*(15-j) for j in (4,5)]
    dualids=[W.index(w) for w in dualwords]
    # Weights p_i = (A_i + B_i*budget)/den, budget in counts.
    A,B,den=[828595,-117415,-124220],[-137,69,68],586960
    assert sum(A)==den and sum(B)==0
    p=[F(a+b*target,den) for a,b in zip(A,B)]
    assert min(p)>=0 and sum(p)==1
    q=[F(89,117392),F(1,1334)]
    beta=F(147957,117392)
    assert min(q)>0
    # Cut out the exact interval on which this same optimal basis works.
    lo,hi=F(1820),F(10296)
    conditions=[(-a,-b) for a,b in zip(A,B)]
    for i,row in enumerate(X):
        s=[row[j] for j in supp]
        z=sum(pj*v for pj,v in zip(p,s))
        assert z<=target and (i not in dualids or z==target)
        c=sum(x*y for x,y in zip(A,s))
        m=sum(x*y for x,y in zip(B,s))-den
        conditions.append((c,m))
    for c,m in conditions:  # c + m*budget <= 0
        if m>0: hi=min(hi,F(-c,m))
        elif m<0: lo=max(lo,F(-c,m))
        else: assert c<=0
    assert lo<=target<=hi
    for j,r in enumerate(V):
        charge=beta+sum(X[i][j]*y for i,y in zip(dualids,q))
        assert sum(r)<=charge and (j not in supp or sum(r)==charge)
    # Exact duality for the entire closed interval via an affine identity.
    obj=lambda v:sum(F(a+b*v,den)*sum(V[j]) for j,a,b in zip(supp,A,B))
    for v in [lo,target,hi]:
        assert obj(v)==beta+sum(q)*v
    # All-positive witness attains every ordinary rank cost simultaneously.
    fixed=[V.index((r,)*k) for r in range(1,k+1)]
    costs=[max(row[j] for row in X) for j in fixed]
    assert costs==[1820,5460,8736,10296]
    line=lambda v:4+12*F(v-costs[0],costs[-1]-costs[0])
    assert all(line(c)>=sum(V[j]) for c,j in zip(costs,fixed))
    assert obj(lo)>line(lo) and obj(hi)>line(hi)
    # Independent route for only the one extra branch: first-rank vs 1112.
    L=n-h
    pmax,j=min(((target-comb(L,k)+comb(j,k))/(h*comb(j,k-2)*(L-1-j)),j)
               for j in range(k-2,L-1))
    assert pmax==F(67,280) and j==8
    assert max((1-pmax)*row[supp[0]]+pmax*row[supp[1]] for row in X)==target
    return dict(policies=len(V),words=len(W),selections=len(W)*N,
                mixture={''.join(map(str,V[i])):str(pi) for i,pi in zip(supp,p)},
                dual={w:str(v) for w,v in zip(dualwords,q)},intercept=str(beta),
                objective=str(obj(target)),fixed_objective=str(line(target)),
                increment=str(obj(target)-line(target)),
                budget_interval=[str(lo/N),str(hi/N)],
                budget_interval_decimal=[float(lo/N),float(hi/N)],
                first_relaxation_probability=str(pmax))

if __name__=='__main__':
    import json
    print(json.dumps(audit(),indent=2))

