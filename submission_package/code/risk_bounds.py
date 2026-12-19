"""Exact finite-panel risk envelopes: common-order DP, relaxation pricing, zero limits, and quotas.

Implements exact integer combinatorial algorithms for:
  - Theorem 2: Common-order dynamic program with primal witness and dual upper-potential certificate.
  - Theorem 3: Exact closed-form minimum price of a positive monotone rank relaxation.
  - Proposition 2: Closed-form noncommuting zero-tolerance limit envelopes (Z_d, L_d, U_d).
  - Section 7: Two-per-half chronologically stratified quota four-count dynamic program.

Only Python standard library modules are required.
"""

from itertools import combinations, product
from math import comb
import json


def _c(n: int, k: int) -> int:
    return comb(n, k) if 0 <= k <= n else 0


def fixed_rank_count(n: int, k: int, h: int, b: int) -> int:
    """Exact sharp breach tail count T_b(n, k, h) for fixed positive rank b."""
    if b <= 0 or h < 1 or h > n - k:
        return 0
    return sum(_c(h + t - 1, t) * _c(n - h - t, k - t) for t in range(b))


def common_order_dp(n: int, k: int, h: int, r: tuple[int, ...], d: int, positive_tol: bool = True, mean_mode: bool = False):
    """Exact Theorem 2 dynamic program for fixed adverse total d.

    Returns (optimal_count, witness_word, dual_certificate_ok).
    r has length k with entries r(0), ..., r(k-1); r(k) = 0 is implicit.
    """
    assert len(r) == k and 0 <= d <= n
    if not positive_tol:
        # At c = 0 only the adverse-first word D^d P^{n-d} is admissible.
        word = "D" * d + "P" * (n - d)
        val = evaluate_word_exact(n, k, h, r, word, positive_tol=False, mean_mode=mean_mode)
        return val, word, True

    def step_weight(i: int, x: int, z: int) -> int:
        L, R, y = i - 1, n - i, d - z
        t_range = range(k) if mean_mode else (i - h,)
        total = 0
        for t in t_range:
            if not (0 <= t < k):
                continue
            for p in range(t + 1):
                left = _c(x, p) * _c(L - x, t - p)
                if not left:
                    continue
                for q in range(k - t):  # strict: at least one sampled P after pivot
                    if t < r[p + q]:
                        total += left * _c(y, q) * _c(R - y, k - t - q)
        return total

    dp = {0: 0}
    parent = {}
    for i in range(1, n + 1):
        z_lo = max(0, d + i - n)
        z_hi = min(i, d)
        nxt = {}
        for z in range(z_lo, z_hi + 1):
            best_val = -1
            best_x = None
            for x in (z - 1, z):
                if x not in dp:
                    continue
                cand = dp[x] + step_weight(i, x, z)
                if cand > best_val:
                    best_val = cand
                    best_x = x
            nxt[z] = best_val
            parent[(i, z)] = best_x
        dp = nxt

    opt = dp[d]
    # Reconstruct maximizing sign word.
    chars = []
    cur = d
    for i in range(n, 0, -1):
        prev = parent[(i, cur)]
        chars.append("D" if cur - prev == 1 else "P")
        cur = prev
    word = "".join(reversed(chars))

    # Independently verify primal witness via selected-pivot formula J_{min(r, ell)} - min(r, ell).
    check_val = evaluate_word_exact(n, k, h, r, word, positive_tol=True, mean_mode=mean_mode)
    assert check_val == opt, (opt, check_val, word)

    # Independently verify dual optimality via reverse dynamic-programming upper potentials.
    phi = {n: {d: 0}}
    for i in range(n, 0, -1):
        x_lo = max(0, d + (i - 1) - n)
        x_hi = min(i - 1, d)
        phi[i - 1] = {}
        for x in range(x_lo, x_hi + 1):
            best = -1
            for z in (x, x + 1):
                if z in phi[i]:
                    cand = step_weight(i, x, z) + phi[i][z]
                    if cand > best:
                        best = cand
            phi[i - 1][x] = best
    dual_ok = phi[0][0] == opt
    for i in range(1, n + 1):
        for x, px in phi[i - 1].items():
            for z in (x, x + 1):
                if z in phi[i] and px < step_weight(i, x, z) + phi[i][z]:
                    dual_ok = False
    assert dual_ok, f"Dual potential certificate failed: opt={opt}, phi0={phi[0][0]}"
    return opt, word, dual_ok


def evaluate_word_exact(n: int, k: int, h: int, r: tuple[int, ...], word: str, positive_tol: bool = True, mean_mode: bool = False) -> int:
    """Evaluate exact attainable breach count on sign word using selected-pivot identity J_j - j."""
    assert len(word) == n
    total = 0
    for C in combinations(range(1, n + 1), k):
        a = sum(word[pos - 1] == "D" for pos in C)
        if a == k:
            continue
        rank = r[a]
        if rank <= 0:
            continue
        if not positive_tol and a >= rank:
            continue
        last_p = max(idx for idx, pos in enumerate(C, 1) if word[pos - 1] == "P")
        j = min(rank, last_p)
        v = C[j - 1] - j
        if mean_mode:
            total += v
        else:
            total += int(v >= h)
    return total


def first_relaxation_price(n: int, k: int, h: int, b: int) -> tuple[int, int, int]:
    """Exact Theorem 3 closed-form sharp tail count for r_*(a) = b + 1{a = k-1} at c > 0.

    Returns (sharp_count, increment_over_Tb, maximizing_j).
    """
    assert 1 <= b < k and 1 <= h <= n - k
    H = h + b - 1
    L = n - h - b
    ell = k - b - 1
    base = fixed_rank_count(n, k, h, b)
    best_inc = -1
    best_j = ell
    for j in range(ell, L + 1):
        added = _c(H, b) * _c(j, ell) * (L - j)
        lost = sum(_c(H, s) * _c(j, k - s) for s in range(b))
        inc = added - lost
        if inc > best_inc:
            best_inc = inc
            best_j = j
    assert best_inc >= _c(H, b) * (n - h - k + 1) > 0
    return base + best_inc, best_inc, best_j


def zero_limit_envelopes(n: int, k: int, h: int, r: tuple[int, ...], d: int) -> tuple[int, int]:
    """Exact Proposition 2 closed-form counts (Z_d, L_d) at c = 0 and fixed-panel c -> 0+."""
    Z_d = 0
    L_d = 0
    for a in range(k):
        b = r[a]
        if b == 0:
            continue
        M = h + b - 1
        if d >= M:
            K = _c(n - d, k - a) * sum(_c(M, u) * _c(d - M, a - u) for u in range(b))
        else:
            K = _c(d, a) * sum(_c(M - d, v) * _c(n - M, k - a - v) for v in range(b - a))
        L_d += K
        if a < b:
            Z_d += K
    return Z_d, L_d


def quota_two_per_half_dp(n: int, h: int, r: tuple[int, ...], positive_tol: bool = True) -> tuple[int, int]:
    """Exact four-count DP for two-per-half chronological stratification (k = 4, quotas 2+2).

    Returns (sharp_count, denominator) where denominator = C(ceil(n/2), 2) * C(floor(n/2), 2).
    """
    n1 = (n + 1) // 2
    n2 = n // 2
    denom = _c(n1, 2) * _c(n2, 2)
    assert len(r) == 4
    best_overall = 0

    for d1 in range(n1 + 1):
        for d2 in range(n2 + 1):
            p1, p2 = n1 - d1, n2 - d2
            # State at prefix length i: (u1, v1, u2) -> prefix D in half1, P in half1, D in half2;
            # v2 = i - u1 - v1 - u2 is determined by i.
            dp = {(0, 0, 0): 0}
            for i in range(1, n + 1):
                t = i - h
                nxt = {}
                for (u1, v1, u2), val in dp.items():
                    v2 = (i - 1) - u1 - v1 - u2
                    # Four possible letter types for position i: (half 1/2, sign D/P).
                    for kind, (du1, dv1, du2, dv2) in (
                        (0, (1, 0, 0, 0)),
                        (1, (0, 1, 0, 0)),
                        (2, (0, 0, 1, 0)),
                        (3, (0, 0, 0, 1)),
                    ):
                        nu1, nv1, nu2, nv2 = u1 + du1, v1 + dv1, u2 + du2, v2 + dv2
                        if nu1 > d1 or nv1 > p1 or nu2 > d2 or nv2 > p2:
                            continue
                        if not positive_tol and kind in (0, 2) and (v1 > 0 or v2 > 0):
                            continue
                        w = 0
                        if 0 <= t < 4:
                            D1p, P1p = d1 - nu1, p1 - nv1
                            D2p, P2p = d2 - nu2, p2 - nv2
                            # Select 2 from half 1 and 2 from half 2 with total before pivot = t.
                            for a1 in range(min(2, u1) + 1):
                                for b1 in range(min(2 - a1, v1) + 1):
                                    s1 = a1 + b1
                                    rem1 = 2 - s1
                                    if s1 > t:
                                        continue
                                    s2 = t - s1
                                    if s2 > 2:
                                        continue
                                    rem2 = 2 - s2
                                    for a2 in range(min(s2, u2) + 1):
                                        b2 = s2 - a2
                                        if b2 > v2:
                                            continue
                                        left_ways = _c(u1, a1) * _c(v1, b1) * _c(u2, a2) * _c(v2, b2)
                                        if not left_ways:
                                            continue
                                        for c1 in range(min(rem1, D1p) + 1):
                                            e1 = rem1 - c1
                                            if e1 > P1p:
                                                continue
                                            for c2 in range(min(rem2, D2p) + 1):
                                                e2 = rem2 - c2
                                                if e2 > P2p:
                                                    continue
                                                if e1 + e2 == 0:
                                                    continue  # need at least one sampled P after pivot
                                                adv = a1 + a2 + c1 + c2
                                                if adv == 4:
                                                    continue
                                                if t < r[adv] and (positive_tol or adv < r[adv]):
                                                    w += left_ways * _c(D1p, c1) * _c(P1p, e1) * _c(D2p, c2) * _c(P2p, e2)
                        key = (nu1, nv1, nu2)
                        cand = val + w
                        if cand > nxt.get(key, -1):
                            nxt[key] = cand
                dp = nxt
            if (d1, p1, d2) in dp and dp[(d1, p1, d2)] > best_overall:
                best_overall = dp[(d1, p1, d2)]
    return best_overall, denom


def run_self_tests() -> dict:
    """Run core verification checks for Theorems 2–3, Proposition 2, and Table 1 quotas."""
    # Check Theorem 3 benchmark (24, 4, 8, b=1) and zero-limit separation.
    u_val, inc, j_star = first_relaxation_price(24, 4, 8, 1)
    assert (u_val, inc, j_star) == (3422, 1602, 9)

    z_by_d, l_by_d, u_by_d = [], [], []
    for d in range(25):
        zd, ld = zero_limit_envelopes(24, 4, 8, (1, 1, 1, 2), d)
        ud, _, _ = common_order_dp(24, 4, 8, (1, 1, 1, 2), d, positive_tol=True)
        assert zd <= ld <= ud
        z_by_d.append(zd)
        l_by_d.append(ld)
        u_by_d.append(ud)
    assert (max(z_by_d), max(l_by_d), max(u_by_d)) == (1820, 3338, 3422)
    assert l_by_d.index(3338) == 18 and u_by_d.index(3422) == 17

    # Check mean vs summed-tail counterexample: n=5, k=3, d=1, r=(1, 2, 2).
    t1, _, _ = common_order_dp(5, 3, 1, (1, 2, 2), 1, positive_tol=True, mean_mode=False)
    t2, _, _ = common_order_dp(5, 3, 2, (1, 2, 2), 1, positive_tol=True, mean_mode=False)
    tm, _, _ = common_order_dp(5, 3, 1, (1, 2, 2), 1, positive_tol=True, mean_mode=True)
    assert (t1, t2, tm) == (7, 3, 9)

    # Check abstention corner tables at (24, 4, 8).
    corners = {}
    for name, tbl in (("2000", (2, 0, 0, 0)), ("0200", (0, 2, 0, 0)), ("0020", (0, 0, 2, 0)), ("0002", (0, 0, 0, 2))):
        corners[name] = max(common_order_dp(24, 4, 8, tbl, d)[0] for d in range(25))
    assert corners == {"2000": 5460, "0200": 4095, "0020": 2484, "0002": 2640}

    # Check Table 1 quota design numbers for n=12, 13, 19, 21, 24.
    expected_quota = {
        (12, 4): (36, 95, 225),
        (13, 4): (60, 165, 315),
        (19, 6): (315, 888, 1620),
        (21, 7): (441, 1278, 2475),
        (24, 8): (784, 2156, 4356),
    }
    for (n, h), (e1, e2, eden) in expected_quota.items():
        q1, den1 = quota_two_per_half_dp(n, h, (1, 1, 1, 1))
        q2, den2 = quota_two_per_half_dp(n, h, (1, 1, 1, 2))
        assert (q1, q2, den1, den2) == (e1, e2, eden, eden), (n, h, q1, q2, den1)

    return {
        "n24_k4_h8_1112": {"Z_max": max(z_by_d), "L_max": max(l_by_d), "U_max": max(u_by_d)},
        "summed_tails_counterexample": {"h1": t1, "h2": t2, "joint_mean_num": tm},
        "abstention_corners": corners,
        "quota_table_verified": len(expected_quota),
    }


if __name__ == "__main__":
    print(json.dumps(run_self_tests(), indent=2))
