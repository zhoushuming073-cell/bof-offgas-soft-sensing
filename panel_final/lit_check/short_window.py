#!/usr/bin/env python3
"""Independent finite-panel checks and exact short-window optimizer, c>0.
No private measurements, repository code, dependencies or internet required.
One denotes an adverse sign (D); zero denotes P. Ranks are r(0)..r(k-1);
r(k)=0 is implicit. All combinatorial arithmetic is exact.
"""
from itertools import combinations, combinations_with_replacement, product
from math import comb
from json import dumps
from fractions import Fraction
from collections import Counter
from functools import lru_cache

def sgn(x):
    return (x > 0) - (x < 0)

def polynomial_max(f, lo, hi, deg):
    """Maximize an integer-valued polynomial on [lo, hi] using forward differences.
    Returns value, first argument. Small intervals are interpolated only up to
    width hi-lo. Coefficients of the ith difference are the ith suffix in
    the binomial basis centered at lo. Never evaluates f off its domain.
    """
    W = hi - lo
    assert W >= 0
    ys = [f(lo+i) for i in range(min(deg,W)+1)]
    coeff = []
    while ys:
        coeff.append(ys[0])
        ys = [b-a for a,b in zip(ys,ys[1:])]
    while len(coeff)>1 and not coeff[-1]:
        coeff.pop()
    def val(p,x):
        # basis C(x,i) via O(deg) exact arithmetic
        acc, w = 0, 1
        for i,a in enumerate(p):
            acc += a*w
            w = w*(x-i)//(i+1)
        return acc
    def runs(p,w):
        """Maximal constant-sign integer intervals of p on 0..w."""
        if w < 0: return []
        if len(p)==1 or w==0: return [(0,w,sgn(p[0]))]
        out = []
        def push(l,r,s):
            if r < l: return
            if out and out[-1][2]==s:
                assert out[-1][1]==l-1
                out[-1]=(out[-1][0],r,s)
            else: out.append((l,r,s))
        for l,r,d in runs(p[1:],w-1):
            # p monotone on [l,r+1]; assign shared endpoint to next interval
            u=r+1 if r==w-1 else r
            sl, su = sgn(val(p,l)), sgn(val(p,u))
            if sl==su:
                push(l,u,sl)
                continue
            assert d != 0
            # strict monotonicity of d*p on [l,u]
            a,b=l,u
            while a<b:
                m=(a+b)//2
                if d*val(p,m)>=0: b=m
                else: a=m+1
            push(l,a-1,-d)
            if val(p,a)==0:
                push(a,a,0)
                a+=1
            push(a,u,d)
        return out
    candidates = {0,W}
    if W>0 and len(coeff)>1:
        for l,r,d in runs(coeff[1:],W-1):
            candidates.update([l,r+1])
    arg=max(candidates,key=lambda i:(val(coeff,i),-i))
    assert val(coeff,arg) == f(lo+arg)
    return val(coeff,arg),lo+arg

def window_count(n,k,h,r,x,w,j):
    """x adverse in first h-1; w is sign tuple h,...,h+m-1;
    j adverse in remaining S=n-h-m+1. Counts only h-tail, not mean.
    """
    m=len(w)
    assert 0<=x<h and 0<=j<=n-h-m+1
    total = 0
    for t in range(m):
        l,higher = h+t-1, n-h-t
        a0 = x + sum(w[:t])
        a1 = j + sum(w[t+1:])
        for p in range(t+1):
            left = comb(a0,p)*comb(l-a0,t-p)
            if not left: continue
            for q in range(k-t): # strict: at least one later favorable
                if r[p+q]>t:
                    total += left*comb(a1,q)*comb(higher-a1,k-t-q)
    return total

def exact(n,k,h,r,d=None):
    """d=None: nondecreasing ranks on 0..k-1. Fixed d: arbitrary ranks."""
    assert len(r)==k and 0 <= min(r) <= max(r) <= k and 1 <= h <= n-k
    mono = d is None
    if mono: assert tuple(sorted(r))==tuple(r)
    else: assert 0 <= d <= n
    m=max(r)
    if m==0: return 0,None
    S=n-h-m+1
    best=(-1,None)
    for tail in product((0,1),repeat=m-1 if mono else m):
        if mono:
            w=(1,)+tail
            x=h-1
            v,j=polynomial_max(lambda a: window_count(n,k,h,r,x,w,a),0,S,k)
        else:
            w=tail
            rem=d-sum(w)
            lo=max(0,rem-S)
            hi=min(h-1,rem)
            if lo>hi: continue
            v,x=polynomial_max(lambda a: window_count(n,k,h,r,a,w,rem-a),lo,hi,k)
            j=rem-x
        if v>best[0]: best=(v, (x,w,j))
    return best

def step(n,k,h,tau):
    """First rank 1 then 2 for all a>=tau and a<k. O(k log(n+1))."""
    assert k>=2 and 1<=tau<k
    L=n-h-1
    def value(j):
        return (comb(n-h,k)-comb(j,k)
                + h*sum(comb(j,q)*comb(L-j,k-1-q) for q in range(tau-1,k-1)))
    def delta(j):
        pos = comb(j,tau-2)*comb(L-1-j,k-tau) if tau>1 else 0
        return h*(pos-comb(j,k-2))-comb(j,k-1)
    if tau==1: return value(0),0
    a,b=k-2,L
    while a<b:
        i=(a+b)//2
        if delta(i)>0: a=i+1
        else: b=i
    return value(a),a

def brute(n,k,h,ranks,fixed):
    """Uncompressed sign words and named draws. Use no window formula."""
    tables={r:[0]*(n+1) for r in ranks}
    draws=[]
    for C in combinations(range(n),k):
        U=[i for i in range(n) if i not in C][h-1]
        draws.append((C, U, sum(i<U for i in C)))
    for w in product((0,1),repeat=n):
        d=sum(w)
        ct=Counter()
        for C,U,t in draws:
            if any(i>U and not w[i] for i in C):
                ct[sum(w[i] for i in C),t]+=1
        for r in ranks:
            v=sum(cnt for (a,t),cnt in ct.items() if r[a]>t)
            tables[r][d]=max(tables[r][d],v)
    tests=0
    for r in ranks:
        if fixed:
            for d,v in enumerate(tables[r]):
                a,_=exact(n,k,h,r,d)
                assert v==a, (n,k,h,r,d,v,a)
                tests+=1
        if tuple(sorted(r))==r:
            v=max(tables[r])
            a,_=exact(n,k,h,r)
            assert v==a, (n,k,h,r,v,a)
            tests+=1
    return tests

def separate():
    """Check the six-unit obstruction to projective boundary equivalence.
    Work in z=100*x, residuals -1,-2,-3,-4,10,20. For the two mixed
    samples every maximizer of regret at z=1 is a favorable term with
    negative slope, hence the fitted z is >1; adverse caps are all <1.
    """
    e=(-1,-2,-3,-4,10,20)
    C0=(1,2,3,4)
    C1=(1,4,5,6)
    C2=(1,3,4,5)
    out={}
    for C in (C0,C1,C2):
        a=sum(e[i-1]<=0 for i in C)
        rank=(1,1,1,2,0)[a]
        if rank:
            vals={i:(1-e[i-1])**2-min(0,e[i-1])**2 for i in C}
            assert all(e[i-1]>1 for i,v in vals.items() if v==max(vals.values()))
            # z_i = |e_i|(sqrt(1.01)-1) < |e_i|/100 for e_i<0.
            assert Fraction(101,100)**2>Fraction(101,100)
            pivot=sorted(C)[rank-1]
            assert pivot<=4
            fail=[i for i in range(1,pivot) if i not in C]
        else: fail=[]
        out[''.join(map(str,C))]=fail
    assert set(C0)&set(C1)<=set(C2)
    assert list(out.values())==[[],[],[2]]
    return out

if __name__=='__main__':
    full=small=step_tests=poly_tests=0
    for n in range(2,10):
        for k in range(1,min(4,n-1)+1):
            for h in range(1,n-k+1):
                fixed=n<=7 and k<=3
                ranks=(product(range(k+1),repeat=k) if fixed
                       else combinations_with_replacement(range(k+1),k))
                ranks=list(ranks)
                num=brute(n,k,h,ranks,fixed)
                part=(n+1)*len(ranks) if fixed else 0
                full+=part
                small+=num-part
    for n in range(3,37):
        for k in range(2,min(8,n-1)+1):
            for h in range(1,n-k+1):
                for t in range(1,k):
                    r=tuple(1+int(a>=t) for a in range(k))
                    v,j=step(n,k,h,t)
                    v2,_=exact(n,k,h,r)
                    assert v==v2,(n,k,h,r,v,v2)
                    step_tests+=1
    # Force isolated zero differences and sign-changing polynomials on long intervals.
    from random import Random
    prng=Random(126)
    for deg in range(1,12):
        for i in range(100):
            a=prng.randint(-200,20)
            b=a+prng.randint(0,450)
            roots=[prng.randint(a,b) for _ in range(deg)]
            sign=prng.choice([-1,1])
            def f(t):
                v=sign
                for e in roots: v*=t-e
                return v
            score,x=polynomial_max(f,a,b,deg)
            best=max(range(a,b+1),key=f)
            assert x==best and score==f(x)
            poly_tests+=1
    print(dumps(dict(positive_tolerance_only=True,
         uncompressed_all_word_comparisons_unknown_d_monotone_n2_9_k1_4=small,
         uncompressed_all_word_comparisons_known_d_arbitrary_n2_7_k1_3=full,
         single_step_vs_polynomial_n3_36_k2_8=step_tests,
         random_polynomials=poly_tests,
         projectivity_counterexample_omitted_violators=separate(),
         n24_k4_h8={r:exact(24,4,8,tuple(map(int,r))) for r in ['1111','1112','1122','1222','2222','1234']},
         trillion_demo_n1e12_k4_h333333333333=exact(10**12,4,333333333333,(1,1,1,2))),
         ensure_ascii=False, indent=2))

