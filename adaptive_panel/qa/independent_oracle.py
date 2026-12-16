#!/usr/bin/env python3
"""Independent finite-panel audit: exhaustive integer witnesses, no dynamic program.

The unit correction is one. For positive tolerance c=1/100 use integer scale
S=3*8**n and ordered thresholds s_i=3*8**i/S. On favorable units
A_i=8**i/S, B_i=300*(8**i/S)**2. On adverse ones A_i=0 and
B_i=900*(8**i/S)**2. Thus B_i >= A_i**2 and s_i is the exact upper
root. At zero tolerance use the SAME moments, with roots 2*A_i.
For every subset the unconstrained minimizer is the midpoint of the
extreme A's. The strict comparison is performed on the quadratic itself
in integers, independently of the rank condition or of a production DP.

All words are enumerated. Suitable for n<=9, NOT a production algorithm.
A string uses 'D' for nonpositive alignment and 'P' for positive.
"""
from itertools import combinations, combinations_with_replacement, product
from fractions import Fraction as F
from math import comb
from functools import lru_cache

def C(n, k):
    return comb(n, k) if n >= k >= 0 else 0

def rank_tail(n, k, r, h):
    # Population-prefix counting, not a sum over selected order statistics.
    if n < k or h > n-k or r == 0:
        return 0
    m = r+h-1
    return sum(C(m,i)*C(n-m,k-i) for i in range(r))

def orders(n, d, zero):
    if zero:
        yield 'D'*d + 'P'*(n-d)
    else:
        for ds in combinations(range(n), d):
            yield ''.join('D' if i in ds else 'P' for i in range(n))

@lru_cache(maxsize=24)
def law(n, k, zero=False):
    """Each word -> exact count by observed a, assigned r, tail index h-1."""
    assert 1 <= k < n
    result = {}
    N = range(n)
    S = 3 * 8**n
    for d in range(n+1):
        for word in orders(n,d,zero):
            A = [0 if z=='D' else 8**i for i,z in enumerate(word)]
            s = [2*x for x in A] if zero else [3*8**i for i in N]
            cB = [0]*n if zero else [s[i]**2-2*A[i]*s[i] for i in N]
            assert 0 <= min(A) <= max(A) <= S and s == sorted(s)
            assert zero or all(100*cB[i] >= A[i]**2 for i in N)
            tails = [[[0]*(n-k) for _ in range(k+1)] for _ in range(k+1)]
            free = 0
            for sub in combinations(N,k):
                held = [j for j in N if j not in sub]
                pos = [j for j in sub if A[j] > 0]
                a = k-len(pos)
                t2 = min(A[j] for j in sub)+max(A[j] for j in sub)
                free += sum(t2*t2 > 4*A[i]*t2 for i in held)
                for r,j in enumerate(sub,1):
                    x2 = min(t2,2*s[j])
                    v = sum(x2*x2 - 4*A[i]*x2 > 4*cB[i] for i in held)
                    assert sum(x2*x2 - 4*A[i]*x2 > 4*cB[i] for i in sub) < r
                    if not pos or (zero and a>=r):
                        expected = 0
                    else:
                        expected = sum(i<j and i<pos[-1] for i in held)
                    assert v == expected, (n,k,word,zero,sub,r,v,expected)
                    for i in range(v):
                        tails[a][r][i] += 1
            # Upper endpoint for the unconstrained sign-count law.
            M = C(n-1,k)
            free_upper = d*(M-C(d-1,k))+sum(M-C(d+j-1,k) for j in range(1,n-d+1))
            assert free == free_upper
            result[word]=tails
    return result

def oracle(n, k, ranks, zero=False, d=None):
    """Maximum count for each tail plus (last entry) maximum total V."""
    assert len(ranks)==k+1 and all(0 <= r <= k for r in ranks)
    best=[-1]*(n-k+1)
    witnesses=['']*len(best)
    for w,T in law(n,k,zero).items():
        if d is not None and w.count('D')!=d:
            continue
        counts=[sum(T[a][r][h] for a,r in enumerate(ranks)) for h in range(n-k)]
        counts.append(sum(counts))
        for j,c in enumerate(counts):
            if c>best[j]:
                best[j],witnesses[j]=c,w
    return tuple(best), tuple(witnesses)

def check_fixed(max_n=9):
    stats=dict(words=0, subsets=0, decisions=0, fixed_tail_max=0,
               fixed_tail_min=0, fixed_mean_max=0)
    for n in range(2,max_n+1):
        for k in range(1,n):
            for zero in (False,True):
                L = law(n,k,zero)
                stats['words'] += len(L)
                stats['subsets'] += len(L)*C(n,k)
                stats['decisions'] += len(L)*C(n,k)*k
                for d in range(n+1):
                    # Lower witness: all P have A=1, all D have A=0.
                    # B=101, Q=1 throughout. c=0.01 has s=1 for every unit.
                    for r in range(1,k+1):
                        maxima,_ = oracle(n,k,(r,)*(k+1),zero,d)
                        mins=[0]*(n-k)
                        for sub in combinations(range(n),k):
                            # D-first ordering on this single lower panel.
                            a = sum(j<d for j in sub)
                            x2 = int(a<k)+int(a==0)
                            if zero and a>=r:
                                x2=0
                            v = sum(x2*x2>4*int(j>=d)*x2+(0 if zero else F(404,100))
                                    for j in range(n) if j not in sub)
                            for j in range(v):
                                mins[j]+=1
                        for h in range(1,n-k+1):
                            hi = (rank_tail(n,k,r,max(h,d+1-r)) if zero else
                                  rank_tail(n,k,r,h)-rank_tail(d,k,r,h))
                            lo = sum(C(d,a)*C(n-d,k-a) for a in range(r)
                                     if zero and d-a>=h)
                            assert maxima[h-1]==hi, (n,k,d,r,h,zero,maxima,hi)
                            assert mins[h-1]==lo
                            stats['fixed_tail_max']+=1
                            stats['fixed_tail_min']+=1
                        if not zero:
                            assert maxima[-1]==r*(C(n,k+1)-C(d,k+1))
                            stats['fixed_mean_max']+=1
    return stats

def check_degenerate(max_n=5):
    """Exact rational directional-derivative test on heterogeneous regrets.

    c=3 and B=A**2/Q give thresholds 3*A/Q on P and -A/Q on D
    before clipping. An extra A=0, B=Q/12 type gives a positive root 1/2.
    Each row is (A,Q,B); optima both interior and clipped, repeated roots,
    asymmetric curvature, B=0, negative adverse A and active ties included.
    """
    pool = [(F(p)*q, F(q), F(p)**2*q) for p,q in (
        (-2,1),(-F(1,2),2),(0,1),(F(1,6),1),(F(1,3),3),
        (F(1,2),1),(1,3),(2,1))]
    pool.append((F(0),F(3),F(1,4)))
    totals={'panels':0,'subset_rank_decisions':0,'strict_breaches':0}
    for zero in (False,True):
        roots=[min(1,max(0,2*A/Q)) if zero else
               min(1,(3*A if A>0 else -A)/Q if A else F(1,2) if B else 0)
               for A,Q,B in pool]
        for n in range(2,max_n+1):
            for mix in combinations_with_replacement(range(len(pool)),n):
                ids=sorted(mix,key=lambda i:roots[i])
                S=[roots[j] for j in ids]
                R=[pool[j] for j in ids]
                U=[max(0,min(1,A/Q)) for A,Q,_ in R]
                gmax=[2*A*u-Q*u*u for (A,Q,B),u in zip(R,U)]
                # Pair (regret, right derivative) lexicographic max = active
                # upper-envelope value and its right directional derivative.
                grad=[[(v-2*A*t+Q*t*t,2*Q*t-2*A) for (A,Q,B),v in zip(R,gmax)]
                      for t in S]
                totals['panels']+=1
                for k in range(1,n):
                    for sub in combinations(range(n),k):
                        held=[i for i in range(n) if i not in sub]
                        pos=[j for j in sub if R[j][0]>0]
                        less = [max(grad[i][j] for j in sub)[1] < 0 for i in held]
                        for r,j in enumerate(sub,1):
                            v=sum(flag and S[i]<S[j] for flag,i in zip(less,held))
                            ub=(sum(i<j and i<pos[-1] for i in held)
                                if pos and (not zero or k-len(pos)<r) else 0)
                            assert v<=ub, (R,zero,sub,r,v,ub)
                            if zero and k-len(pos)<r:
                                assert v >= sum(R[i][0]<=0 for i in held)
                            totals['subset_rank_decisions']+=1
                            totals['strict_breaches']+=v
    return totals

def diagnostic(max_n=6):
    """Search all maps, except the redundant all-adverse choice r(k)."""
    results={'policies':0,'tails_differ_from_mean':0,'first_difference':None,
             'strict_nonblock':None,'first_robust_slack':None}
    for n in range(3,max_n+1):
        for k in range(2,n):
            for policy in product(range(k+1),repeat=k):
                ranks=policy+(0,)
                best,words=oracle(n,k,ranks)
                results['policies']+=1
                if sum(best[:-1]) != best[-1]:
                    results['tails_differ_from_mean']+=1
                    if results['first_difference'] is None:
                        results['first_difference']=(n,k,ranks,best,words)
                if results['strict_nonblock'] is None:
                    for h in range(n-k):
                        q=best[h]
                        if all(sum(T[a][r][h] for a,r in enumerate(ranks)) < q
                               for w,T in law(n,k).items()
                               if 'P' not in w.strip('P') or 'D' not in w.strip('D')):
                            results['strict_nonblock']=(n,k,ranks,h+1,q,words[h])
                if results['first_robust_slack'] is None and min(policy)>=1 and max(policy)>min(policy):
                    base = min(policy)
                    for h in range(n-k):
                        if rank_tail(n,k,base,h+1)<best[h]<rank_tail(n,k,base+1,h+1):
                            results['first_robust_slack']=(n,k,ranks,h+1,best[h],words[h])
    return results

if __name__=='__main__':
    import json
    print(json.dumps(dict(witnesses=check_fixed(), degeneracies=check_degenerate(),
                          adaptive=diagnostic()),indent=2))

