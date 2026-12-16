#!/usr/bin/env python3
"""Reference verifier for a sign-adaptive finite-panel certificate (standard library).

Upper proof: one integer potential per feasible prefix, checked against *both*
possible next letters. Lower proof: one actual D/P order, replayed by integer
quadratic tests on every subset when modest in size. The zero case avoids
a graph entirely via conditioning on the sampled nonpositive count. This is
a review implementation, not a package for industrial process control.
"""
from __future__ import annotations
from dataclasses import dataclass
from itertools import combinations
from math import comb
from fractions import Fraction
import json

def C(n, k):
    return comb(n,k) if 0 <= k <= n else 0

@dataclass(frozen=True)
class Claim:
    count: int
    total: int
    d: int
    word: str

    @property
    def ratio(self):
        return Fraction(self.count, self.total)

@dataclass(frozen=True)
class Request:
    n: int
    k: int
    ranks: tuple[int,...]
    h: int = 1
    d: int | None = None
    zero: bool = False
    mean: bool = False
    observed: int | None = None

    def __post_init__(self):
        n, k = self.n, self.k
        if type(n)!=int or type(k)!=int or not 1<=k<n:
            raise ValueError("require integer 1<=k<n")
        if type(self.h)!=int or not 1<=self.h<=n-k:
            raise ValueError("require integer 1<=h<=n-k")
        if type(self.zero)!=bool or type(self.mean)!=bool:
            raise ValueError("mean and zero must be bool")
        if len(self.ranks) not in (k,k+1) or not all(type(t)==int and 0<=t<=k for t in self.ranks):
            raise ValueError("one integer rank in 0,...,k for each observed count 0,...,k-1")
        object.__setattr__(self, "ranks", tuple(self.ranks[:k])+(0,))
        for z, hi in ((self.d,n),(self.observed,k)):
            if z is not None and not (type(z)==int and 0<=z<=hi):
                raise ValueError("invalid sign count")
        if self.d is not None and self.ways(self.d)==0:
            raise ValueError("impossible conditional stratum")

    def ways(self,d):
        a=self.observed
        return C(self.n,self.k) if a is None else C(d,a)*C(self.n-d,self.k-a)

    def totals(self):
        candidates=range(self.n+1) if self.d is None else [self.d]
        return {d:self.ways(d)*(self.n-self.k if self.mean else 1)
                for d in candidates if self.ways(d)}

    def active(self,d):
        return [a for a in range(self.k) if self.ranks[a] and
                (self.observed is None or a==self.observed) and
                C(d,a)*C(self.n-d,self.k-a)]

    def cuts(self):
        # Only positions h,...,h+max(rank)-1 can affect one tail.
        last=max(self.ranks) if self.observed is None else self.ranks[self.observed]
        if not last: return range(0)
        return range(1,self.n) if self.mean else range(self.h,self.h+last)

    def zero_count(self,d,lower=False):
        # D precede all positive caps. Conditional on a, unselected adverse
        # units breach when a<r(a); count remaining favorable order ranks.
        n,k=self.n,self.k
        ans=0
        for a in self.active(d):
            r=self.ranks[a]
            if r<=a:
                continue
            N,K=n-d,k-a
            if self.mean:
                v=(d-a)*C(N,K)
                if not lower:
                    v+=(r-a)*C(N,K+1)
            elif d-a>=self.h:
                v=C(N,K)
            elif lower:
                v=0
            else:
                cutoff=self.h-(d-a)+(r-a)-1
                v=sum(C(cutoff,i)*C(N-cutoff,K-i) for i in range(r-a))
            ans+=C(d,a)*v
        return ans

    def nodes(self,d,i):
        # Reachable #D counts after i letters of a length-n word.
        return range(max(0,d+i-self.n),min(i,d)+1)

    def paths(self,d,j,x):
        for delta in (0,1):
            if x+delta in self.nodes(d,j):
                yield "D" if delta else "P",x+delta

    def weight(self,d,j,x,z):
        # Truncated generating functions: coeff of selected D degree l before
        # the cut times accepted D degrees after it. Omit the all-D tail.
        k=self.k
        total=0
        for t in range(max(0,k-self.n+j),min(j,max(self.ranks))) if self.mean else [j-self.h]:
            m=k-t
            left_d=x; left_p=j-1-x
            right_d=d-z; right_p=self.n-j-right_d
            for l in range(max(0,t-left_p),min(left_d,t)+1):
                prefix=C(left_d,l)*C(left_p,t-l)
                suffix=sum(C(right_d,q)*C(right_p,m-q)
                           for q in range(max(0,m-right_p),min(right_d,m-1)+1)
                           if self.ranks[l+q]>t and
                           (self.observed is None or l+q==self.observed))
                total+=prefix*suffix
        return total

def solve_one(req,d):
    """Construct an integer feasible potential and one attaining path."""
    cuts=req.cuts()
    if req.zero or not cuts or not req.active(d):
        return (req.zero_count(d) if req.zero else 0), "D"*d+"P"*(req.n-d), {}
    phi={cuts.stop-1:dict.fromkeys(req.nodes(d,cuts.stop-1),0)}
    arc={}
    for j in reversed(cuts):
        layer={}
        for x in req.nodes(d,j-1):
            val,label,z=max((req.weight(d,j,x,z)+phi[j][z],b,z)
                            for b,z in req.paths(d,j,x))
            layer[x]=val
            arc[j-1,x]=(label,z)
        phi[j-1]=layer
    start=cuts.start-1
    score,x=max((value,x) for x,value in phi[start].items())
    word="D"*x+"P"*(start-x)
    for j in cuts:
        b,x=arc[j-1,x]
        word+=b
    word+="D"*(d-x)+"P"*(req.n-len(word)-d+x)
    return score,word,phi

def certify(req,proof=False):
    best=None
    graphs={}
    for d,den in req.totals().items():
        count,w,G=solve_one(req,d)
        if proof:
            graphs[d]=G
        if best is None or count*best.total>best.count*den:
            best=Claim(count,den,d,w)
    return (best,graphs) if proof else best

def sharp(n,k,ranks,*,h=1,d=None,zero=False,mean=False,observed=None):
    return certify(Request(n,k,tuple(ranks),h,d,zero,mean,observed))

def independent_arc(req,d,j,x,z):
    """Alternative cut count: condition first on total a and subtract
    assignments whose suffix selections are all nonpositive."""
    k=req.k
    ans=0
    for a in req.active(d):
        ts=range(req.ranks[a]) if req.mean else [j-req.h]
        for t in ts:
            if t>=req.ranks[a] or t<0:
                continue
            m=k-t
            pairs=sum(C(x,l)*C(j-1-x,t-l)*C(d-z,a-l)*C(req.n-j-d+z,m-a+l)
                      for l in range(a+1))
            pairs-=C(d-z,m)*C(x,a-m)*C(j-1-x,k-a)
            ans+=pairs
    return ans

def replay(req,word):
    """Quadratic lower proof at c=.01 or c=0 (not a call to a rank DP)."""
    n,k=req.n,req.k
    if len(word)!=n or not set(word)<=set("DP") or (req.zero and "PD" in word):
        raise ValueError("bad witness")
    A=[8**i if char=="P" else 0 for i,char in enumerate(word)]
    caps=[2*a for a in A] if req.zero else [3*8**i for i in range(n)]
    scaled=[s*(s-2*a) for a,s in zip(A,caps)]
    score=0
    for sample in combinations(range(n),k):
        a=sum(A[i]==0 for i in sample)
        if req.observed is not None and req.observed!=a:
            continue
        r=req.ranks[a]
        if not r:
            continue
        act=min(min(A[i] for i in sample)+max(A[i] for i in sample),
                2*caps[sample[r-1]])
        breaches=sum(act*(act-4*A[i])>4*scaled[i]
                     for i in range(n) if i not in sample)
        score+=breaches if req.mean else int(breaches>=req.h)
    return score

def verify(req,candidate,graphs,brute_limit=15000):
    """No optimizer call. Verify a supplied potential family and a candidate path.

    A feasible potential majorizes every path by telescoping. For larger
    panels the lower score is checked edge-by-edge rather than by raw subset
    enumeration. At zero every feasible cap order has all D first.
    """
    def check(ok,msg):
        if not ok:
            raise ValueError(msg)
    n,k=req.n,req.k
    denoms=req.totals()
    check(candidate.d in denoms and candidate.total==denoms[candidate.d] and
          type(candidate.count)==int and 0<=candidate.count<=candidate.total,
          "invalid candidate or denominator")
    check(set(graphs)==set(denoms),"incomplete sign counts")
    cuts=req.cuts()
    w=candidate.word
    check(len(w)==n and set(w)<=set("DP") and w.count("D")==candidate.d,"invalid word")
    if req.zero:
        check("PD" not in w,"D must be first at zero")
    def upper(v,den):
        check(type(v)==int and 0 <= v and
              v*candidate.total <= candidate.count*den, "insufficient upper proof")
    verified=0
    for d,den in denoms.items():
        if req.zero or not cuts or not req.active(d):
            upper(req.zero_count(d) if req.zero else 0,den)
            continue
        G=graphs[d]
        end=cuts.stop-1
        for x in req.nodes(d,end):
            check(type(G[end][x])==int and G[end][x]>=0,"bad terminal")
        for x in req.nodes(d,cuts.start-1):
            upper(G[cuts.start-1][x],den)
        for j in cuts:
            for x in req.nodes(d,j-1):
                for ch,z in req.paths(d,j,x):
                    check(type(G[j-1][x])==int and
                          G[j-1][x]>=G[j][z]+independent_arc(req,d,j,x,z),
                          "violated dual inequality")
                    verified+=1
    d=candidate.d
    if C(n,k)<=brute_limit:
        score=replay(req,w)
    elif req.zero:
        score=req.zero_count(d)
    else:
        score=sum(independent_arc(req,d,j,w[:j-1].count("D"),w[:j].count("D"))
                  for j in cuts)
    check(score==candidate.count,"witness does not attain candidate")
    return verified

def fixed_lower(n,k,ranks,*,h=1,d,zero=False,mean=False,observed=None):
    """Sharp minimax-regret LOWER endpoint at a *known* population count."""
    req=Request(n,k,tuple(ranks),h,d,zero,mean,observed)
    num=req.zero_count(d,lower=True) if zero else 0
    return Fraction(num,req.totals()[d])

def demo():
    examples=[]
    for n,k,r,h in ((24,4,(1,1,1,1),8),(24,4,(1,1,1,2),8),
                    (6,3,(0,3,2),1),(5,3,(1,1,2),1)):
        for zero in (False,True):
            for mean in (False,True):
                q=Request(n,k,r,h,zero=zero,mean=mean)
                x,G=certify(q,True)
                edges=verify(q,x,G)
                examples.append(dict(n=n,k=k,r=r,h=h,zero=zero,mean=mean,
                                     **x.__dict__,inequalities=edges))
    return examples

if __name__=="__main__":
    print(json.dumps(demo(),indent=2))

