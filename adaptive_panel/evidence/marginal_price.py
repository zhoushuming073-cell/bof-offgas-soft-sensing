"""Exact deterministic first-relaxation price; see MARGINAL_PRICE.md.

Run with Python 3.10+ and no third-party packages:
    python -B marginal_price.py --check
    python -B marginal_price.py --n 24 --k 4 --b 1 --h 8
All certificates are integer counts out of C(n,k), not simulations.
"""
import argparse
from fractions import Fraction
from itertools import combinations
from math import comb
import json


def C(n, k):
    return comb(n, k) if 0 <= k <= n else 0


def check(ok, details):
    if not ok:
        raise ValueError(details)


def T(n, k, b, h):
    return sum(C(h+t-1, t)*C(n-h-t, k-t) for t in range(b))


def marginal(n, k, b, h):
    check(1 <= b < k < n and 1 <= h <= n-k, "need 1 <= b < k < n and 1 <= h <= n-k")
    H, L, ell = h+b-1, n-h-b, k-b-1
    weights = [C(H, s) for s in range(b+1)]

    def G(j):
        added = weights[b]*C(j, ell)*(L-j)
        missed = sum(weights[s]*C(j, k-s) for s in range(b))
        return added-missed

    # The forward difference divided by positive C(j,ell) decreases strictly.
    # Only integer comparisons are needed to locate the first nonincrease.
    lo, hi = ell, L
    while lo < hi:
        mid = (lo+hi)//2
        if G(mid+1) > G(mid):
            lo = mid+1
        else:
            hi = mid
    j = lo
    price = G(j)
    floor = weights[b]*(n-h-k+1)
    baseline = T(n, k, b, h)
    zero = baseline if b < k-1 else T(n, k, k, h)
    den = C(n, k)
    check(0 < floor <= price <= den-baseline, "invalid price")
    check(j < L and (j == ell or G(j-1) < price) and G(j+1) <= price, "mode error")
    return dict(n=n, k=k, b=b, h=h, j=j, prefix_D=H, next_P=1, suffix_D=j,
                suffix_P=L-j, fixed=baseline, increment=price, increment_lower=floor,
                relaxed=baseline+price, zero_tolerance=zero, denominator=den,
                relaxed_probability=str(Fraction(baseline+price, den)))


def two_variable(n, k, b, h):
    """Reference scan before proving saturation; no search over policies."""
    H, L, ell = h+b-1, n-h-b, k-b-1
    def value(x, j):
        cap = sum(C(h+t-1, t)*(C(n-h-t, k-t)-C(j+max(x-h-t, 0), k-t))
                  for t in range(b))
        return cap+C(x, b)*C(j, ell)*(L-j)
    return max((value(x, j), x, -j) for x in range(H+1) for j in range(L+1))


def direct(n, k, zero):
    """Direct, exact loss evaluation on geometric witnesses, no order-event test.

    For c=1/100 use Q=1, common scale S=3*9**n and unscaled thresholds
    3*9**i. A is zero on D and 9**i / S on P. Choose B so cB equals
    s^2-2As. This gives A^2 <= B, 0 <= s < 1 and a common equal-curvature
    minimax midpoint for all subsets. At c=0 use the same A and B with
    thresholds 2A. At zero a D-first ordering suffices.
    """
    best = [[0]*(n-k) for _ in range(k)]
    words = ((1 << d)-1 for d in range(n+1)) if zero else range(1 << n)
    indices = tuple(range(n))
    subsets = [(sub, tuple(i for i in indices if i not in sub))
               for sub in combinations(indices, k)]
    checks = 0
    for word in words:
        A = [0 if word & (1 << i) else 9**i for i in indices]
        caps = [2*a for a in A] if zero else [3*9**i for i in indices]
        cB = [s*s-2*a*s for a, s in zip(A, caps)]
        check(zero or all(100*x >= a*a for a, x in zip(A, cB)), "infeasible witness")
        counts = [[0]*(n-k) for _ in range(k)]
        for sub, held in subsets:
            align = [A[i] for i in sub]
            a = align.count(0)
            twice_mid = max(align)+min(align)
            for b in range(1, k):
                rank = b+int(a == k-1)
                u = 0 if a == k else min(twice_mid, 2*caps[sub[rank-1]])
                breaches = sum(u*u-4*A[i]*u > 4*cB[i] for i in held)
                checks += 1
                for h in range(breaches):
                    counts[b][h] += 1
        for b in range(1, k):
            best[b] = [max(x, y) for x, y in zip(best[b], counts[b])]
    return best, checks


def verify():
    tested = {"oracle_decisions": 0, "exact_tail_checks": 0, "two_variable_checks": 0}
    for n in range(3, 10):
        for k in range(2, n):
            for target, zero in [("relaxed", False), ("zero_tolerance", True)]:
                opt, total = direct(n, k, zero)
                tested["oracle_decisions"] += total
                for b in range(1, k):
                    for h in range(1, n-k+1):
                        v = marginal(n, k, b, h)
                        check(v[target] == opt[b][h-1], (v, target, opt[b][h-1]))
                        tested["exact_tail_checks"] += 1
    for n in range(3, 25):
        for k in range(2, n):
            for b in range(1, k):
                for h in range(1, n-k+1):
                    v = marginal(n, k, b, h)
                    opt = two_variable(n, k, b, h)
                    check((v["relaxed"], v["prefix_D"], -v["j"]) == opt, (v, opt))
                    tested["two_variable_checks"] += 1
    return tested


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--n", type=int, default=24)
    p.add_argument("--k", type=int, default=4)
    p.add_argument("--b", type=int, default=1)
    p.add_argument("--h", type=int, default=8)
    p.add_argument("--check", action="store_true")
    args = p.parse_args()
    output = {"first_price": marginal(args.n, args.k, args.b, args.h)}
    if args.check:
        output["verification"] = verify()
    print(json.dumps(output, indent=2))
