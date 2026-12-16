"""Sharp fixed-quota rank certificates on a fixed, known partition.

This module depends only on the standard library. A stratum has n[g] units and
one draws k[g] labels uniformly within it, independently across strata. The
rule uses the total sampled adverse count, not unobserved outcomes. Labels
are recovered for complete units. The same fixed ordering is used for all draws.
"""
from dataclasses import dataclass
from fractions import Fraction
from functools import lru_cache
from itertools import product
from math import comb, prod
import argparse
import json


def choose(n, k):
    return comb(n, k) if 0 <= k <= n else 0


@dataclass(frozen=True)
class Certificate:
    count: int
    total: int
    d: tuple
    word: tuple  # (zero-based stratum, adverse indicator)
    states: int

    @property
    def fraction(self):
        return Fraction(self.count, self.total)


def design(n, k):
    n,k=tuple(n),tuple(k)
    if not n or len(n) != len(k):
        raise ValueError("nonempty equal-length n and k")
    if any(type(m) is not int or m < 1 or type(s) is not int or not 0 <= s <= m
           for m,s in zip(n,k)) or not 1 <= sum(k) < sum(n):
        raise ValueError("integer 0 <= k[g] <= n[g] and 1 <= total k < total n")
    return n,k,sum(n),sum(k),prod(comb(m,s) for m,s in zip(n,k))


def _validate(n,k,r,h,d):
    n,k,M,K,N=design(n,k)
    r=tuple(r)
    if len(r) not in (K,K+1) or any(type(b) is not int or not 0 <= b <= K for b in r):
        raise ValueError("supply K or K+1 integer ranks in [0,K]; all-adverse is off")
    if type(h) is not int or not 1 <= h <= M-K:
        raise ValueError("tail h must be an integer in [1,total n-total k]")
    if d is not None:
        d=tuple(d)
        if len(d)!=len(n) or any(type(j) is not int or not 0 <= j <= m for j,m in zip(d,n)):
            raise ValueError("invalid vector of stratum adverse totals")
    return n,k,M,K,N,r[:K]+(0,),d


@lru_cache(maxsize=50_000)
def _local(k,pd,pp,sd,sp):
    """Terms (number sampled before pivot, #D sampled, sampled P after, multiplicity)."""
    vals={}
    for a in range(min(k,pd)+1):
        for b in range(min(k-a,pp)+1):
            for c in range(max(0,k-a-b-sp),min(k-a-b,sd)+1):
                e=k-a-b-c
                key=(a+b,a+c,int(e>0))
                vals[key]=vals.get(key,0)+comb(pd,a)*comb(pp,b)*comb(sd,c)*comb(sp,e)
    return tuple(vals.items())


@lru_cache(maxsize=220_000)
def _coeffs(k,p,s):
    """Multivariate convolution for product-SRS, fixed omitted pivot."""
    if len(k)==1:
        out=_local(k[0],p[0],p[1],s[0],s[1])
        return tuple((t,a,v) for (t,a,z),v in out if z)
    terms={ (0,0,0):1 }
    for g,quota in enumerate(k):
        q={}
        for (t,a,z),v in _local(quota,p[2*g],p[2*g+1],s[2*g],s[2*g+1]):
            for (j,b,w),u in terms.items():
                key=(t+j,a+b,z|w)
                q[key]=q.get(key,0)+v*u
        terms=q
        if not terms:
            return ()
    return tuple((t,a,v) for (t,a,z),v in terms.items() if z)


def _one_d(n,k,M,K,r,h,d,zero,mean,weighted=None):
    weighted=((k,1),) if weighted is None else weighted
    totals=tuple(v for m,a in zip(n,d) for v in (a,m-a))
    # An assignment of another cap position to a (stratum,sign) is one DP edge.
    # A fixed prefix contributes no further reward once no rank can reach the pivot.
    end=M if mean else h+max(r)-1
    choices={}
    explored=0
    @lru_cache(None)
    def visit(p):
        nonlocal explored
        explored+=1
        idx=sum(p)+1
        if idx>end:
            return 0
        t_omitted=idx-h
        best=-1
        for j in range(len(totals)):
            if p[j]==totals[j] or (zero and j%2 and sum(p[::2]) != sum(d)):
                continue
            new=p[:j]+(p[j]+1,)+p[j+1:]
            v=0
            if mean or 0 <= t_omitted < max(r):
                s=tuple(o-a for o,a in zip(totals,new))
                v=sum(mass*w for q,mass in weighted for t,a,w in _coeffs(q,p,s)
                      if t<r[a] and (mean or t==t_omitted) and (not zero or a<r[a]))
            v+=visit(new)
            if v>best:
                best=v
                choices[p]=j
        if best < 0:
            raise RuntimeError("incomplete admissible order")
        return best
    p=(0,)*len(totals)
    value=visit(p)
    w=[]
    while p in choices:
        j=choices[p]
        w.append((j//2,1-j%2))
        p=p[:j]+(p[j]+1,)+p[j+1:]
    # Complete the zero-tie constrained order with remaining D before P.
    for is_p in (0,1):
        for j in range(is_p,len(totals),2):
            w.extend([(j//2,1-is_p)]*(totals[j]-p[j]))
    visit.cache_clear()
    return value,tuple(w),explored


def sharp(n,k,r,h=1,*,d=None,zero=False,mean=False):
    """Maximize one unconditional tail or mean over attainable signed orders.

    Known d must give adverse counts in EACH stratum. When omitted, all counts
    are adversarial. The bound is unconditional over the product-SRS reveal;
    it does not claim per-observed-composition coverage. The mean ignores h.
    """
    n,k,M,K,N,r,d=_validate(n,k,r,h,d)
    best=(-1,None,None)
    states=0
    for a in product(*(range(m+1) for m in n)) if d is None else (d,):
        val,w,s=_one_d(n,k,M,K,r,h,a,zero,mean)
        if val>best[0]:
            best=(val,a,w)
        states+=s
    count,dc,w=best
    total=N*(M-K if mean else 1)
    if not 0<=count<=total:
        raise ArithmeticError("invalid exact count")
    return Certificate(count,total,tuple(dc),tuple(w),states)


def sharp_mixture(n,quota_weights,r,h=1,*,d=None,zero=False,mean=False):
    """Exact worst one-word weighted score, post-lock quota lottery experiment.

    quota_weights maps quota vectors to NONNEGATIVE integer mass per DRAW of
    that quota, not aggregate probability mass per quota. All share total k.
    If a type's probability is p, convert p/Z_q to integer units first.
    A common multiplier changes numerator and denominator but not the risk.
    """
    n=tuple(n)
    packed=[]
    M=K=None
    N=0
    for raw_k,mass in quota_weights.items():
        _,q,n_total,k_total,z=design(n,raw_k)
        if type(mass) is not int or mass<0 or (K is not None and K!=k_total):
            raise ValueError("integer draw weights and constant total k required")
        M,K=n_total,k_total
        if mass:
            packed.append((q,mass))
            N+=z*mass
    if not packed:
        raise ValueError("no positive total mass")
    k=packed[0][0]
    n,k,M,K,_,r,d=_validate(n,k,r,h,d)
    best=(-1,None,None)
    states=0
    for a in product(*(range(m+1) for m in n)) if d is None else (d,):
        val,w,s=_one_d(n,k,M,K,r,h,a,zero,mean,tuple(packed))
        if val>best[0]:
            best=(val,a,w)
        states+=s
    count,dc,w=best
    total=N*(M-K if mean else 1)
    if not 0<=count<=total:
        raise ArithmeticError("invalid exact count")
    return Certificate(count,total,tuple(dc),tuple(w),states)


def count_word(n,k,r,word,h=1,*,mean=False,zero=False):
    """Compute score along a supplied word (witness check; not exhaustive replay)."""
    n,k,M,K,N,r,_=_validate(n,k,r,h,None)
    w=tuple(word)
    if (len(w)!=M or any(not 0 <= j < len(n) or a not in (0,1) for j,a in w)
            or tuple(sum(j==g for j,a in w) for g in range(len(n))) != n):
        raise ValueError("invalid colored sign order")
    if zero and [a for j,a in w]!=sorted([a for j,a in w],reverse=True):
        raise ValueError("zero allowance requires D-first order")
    totals=[0]*(2*len(n))
    for j,a in w:
        totals[2*j+1-a]+=1
    p=[0]*len(totals)
    score=0
    for i,(j,a) in enumerate(w,start=1):
        z=p.copy()
        z[2*j+1-a]+=1
        t0=i-h
        if mean or 0<=t0<K:
            s=tuple(x-y for x,y in zip(totals,z))
            score+=sum(v for t,a,v in _coeffs(k,tuple(p),s) if t<r[a]
                       and (mean or t==t0) and (not zero or a<r[a]))
        p=z
    return score


def allocations(n,H):
    """All bounded compositions of H into the known stratum capacities."""
    if not n:
        if H==0:
            yield ()
        return
    low=max(0,H-sum(n[1:]))
    for h in range(low,min(n[0],H)+1):
        for v in allocations(n[1:],H-h):
            yield (h,*v)


def fixed(n,k,b,h):
    """Independent fixed-rank shortcut, unknown stratum signs.

    At most b-1 sampled labels among the first H=h+b-1 cap positions. All-P
    realizes this event including at c=0. Return count, denominator, allocation.
    """
    n,k,M,K,N=design(n,k)
    if (type(b) is not int or type(h) is not int or
            not 1 <= b <= K or not 1 <= h <= M-K):
        raise ValueError("invalid rank or tail")
    H=h+b-1
    best=(-1,None)
    for alloc in allocations(n,H):
        x=[1]+[0]*(b-1)
        for nn,kk,aa in zip(n,k,alloc):
            p=[choose(aa,i)*choose(nn-aa,kk-i) for i in range(b)]
            x=[sum(p[i]*x[t-i] for i in range(t+1)) for t in range(b)]
        v=sum(x)
        if v>best[0]:
            best=(v,alloc)
    return best[0],N,best[1]



def first_relaxation_mixture(n,quota_weights,h):
    """Positive allowance, r(a)=1+1{a=K-1}, K>=2.

    Place all D in first h, then P pivot. Optimize only the stratum allocation
    H of the first h units, the pivot stratum and suffix vector j of D totals.
    Supports one quota or a common draw-mass weighted lottery over quotas.
    This proof does NOT assume a D-first global sign ordering.
    """
    n=tuple(n)
    K=None
    masses=[]
    total=0
    for v,m in quota_weights.items():
        n,k,N,S,Z=design(n,v)
        if type(m) is not int or m<0 or (K is not None and S!=K):
            raise ValueError("same total k and integer draw mass required")
        K=S
        if m>0:
            masses.append((k,m))
            total+=Z*m
    if not masses or K<2 or type(h) is not int or not 1<=h<=N-K:
        raise ValueError("need a positive quota law, K>=2 and valid tail h")
    G=len(n)
    ix=range(G)
    best=(-1,None)
    num=0
    for H in allocations(n,h):
        base=sum(m*prod(choose(n[g]-H[g],k[g]) for g in ix) for k,m in masses)
        for g0 in ix:
            if H[g0]>=n[g0]:
                continue
            L=tuple(n[g]-H[g]-(g==g0) for g in ix)
            for j in product(*(range(l+1) for l in L)):
                y=base
                for k,m in masses:
                    gain=sum(H[g]*(L[s]-j[s])*
                             prod(choose(j[i],k[i]-(i==g)-(i==s)) for i in ix)
                             for g in ix for s in ix if H[g] and L[s]>j[s])
                    loss=prod(choose(j[i],k[i]) for i in ix)
                    y+=m*(gain-loss)
                if y>best[0]:
                    best=(y,(H,g0,L,j))
                num+=1
    count,(H,g0,L,j)=best
    d=tuple(H[g]+j[g] for g in ix)
    w=tuple((g,1) for g in ix for _ in range(H[g]))+((g0,0),)+tuple(
        (g,a) for g in ix for a,s in ((1,j[g]),(0,L[g]-j[g])) for _ in range(s))
    if not 0<=count<=total:
        raise ArithmeticError("invalid first-relaxation count")
    return Certificate(count,total,d,w,num)


def first_relaxation(n,k,h):
    """Single-quota first relaxation, sharp under positive allowance."""
    return first_relaxation_mixture(n,{tuple(k):1},h)



def rank1_profile(n,k):
    """Fast all-P profile and one simultaneous attainer, unknown signs only.

    Sort all per-stratum positive avoidance factors by existing numerical value
    (each stratum contributes a nonincreasing sequence). Largest h can always
    be selected as stratum prefixes. This exception lets us sum the sharp tails.
    """
    n,k,M,K,Z=design(n,k)
    factors=[(Fraction(m-s-j,m-j),g,j) for g,(m,s) in enumerate(zip(n,k))
             for j in range(m-s)]
    factors.sort(key=lambda it:(-it[0],it[1],it[2]))
    p=Fraction(1)
    tail=[]
    for x,g,j in factors:
        p*=x
        c=p*Z
        if c.denominator!=1:
            raise ArithmeticError("nonintegral count")
        tail.append(c.numerator)
    w=tuple((g,0) for x,g,j in factors)+tuple(
        (g,0) for g,q in enumerate(k) for _ in range(q))
    return tuple(tail),Z,w


def min_tail(n,k,b=1,alpha=Fraction(1,5)):
    """Smallest h certified for a constant rank; None if no such tail."""
    return next((h for h in range(1,sum(n)-sum(k)+1)
                 if Fraction(*fixed(n,k,b,h)[:2])<=alpha),None)


def share_word(word):
    return " ".join(f"{g+1}{'D' if a else 'P'}" for g,a in word)


if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("n",help="comma-separated stratum sizes")
    p.add_argument("k",help="comma-separated sampling quotas")
    p.add_argument("rank",help="comma-separated rank by total adverse count")
    p.add_argument("--h",type=int,default=1)
    p.add_argument("--d",help="optional vector of known adverse totals")
    p.add_argument("--zero",action="store_true")
    p.add_argument("--mean",action="store_true")
    a=p.parse_args()
    v=lambda s:tuple(int(t) for t in s.split(","))
    ans=sharp(v(a.n),v(a.k),v(a.rank),a.h,d=None if a.d is None else v(a.d),zero=a.zero,mean=a.mean)
    print(json.dumps(dict(count=ans.count,total=ans.total,fraction=str(ans.fraction),
                          d=ans.d,word=share_word(ans.word),states=ans.states),indent=2))
