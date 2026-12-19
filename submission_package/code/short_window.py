"""Exact short-window integer polynomial optimizer and projective-boundary counterexample.

Implements Proposition 1 (compression of a single positive-tolerance tail to the
active m-letter pivot window with exact recursive forward-difference polynomial
maximization), the closed-form single-step 1 -> 2 rank-switch optimizer, and the
six-unit obstruction to common retained-boundary representation.

Only Python standard library modules are required.
"""

from collections import Counter
from fractions import Fraction
from itertools import combinations, combinations_with_replacement, product
from math import comb
import json
import random


def _sgn(x: int) -> int:
    return (x > 0) - (x < 0)


def polynomial_max_exact(f, lo: int, hi: int, deg: int) -> tuple[int, int]:
    """Maximize an integer-valued polynomial of degree <= deg on [lo, hi] via forward differences."""
    width = hi - lo
    assert width >= 0
    ys = [f(lo + i) for i in range(min(deg, width) + 1)]
    coeff = []
    while ys:
        coeff.append(ys[0])
        ys = [b - a for a, b in zip(ys, ys[1:])]
    while len(coeff) > 1 and coeff[-1] == 0:
        coeff.pop()

    def eval_binom(p, x: int) -> int:
        acc, w = 0, 1
        for i, a in enumerate(p):
            acc += a * w
            w = w * (x - i) // (i + 1)
        return acc

    def sign_runs(p, w: int):
        if w < 0:
            return []
        if len(p) == 1 or w == 0:
            return [(0, w, _sgn(p[0]))]
        out = []

        def push(l: int, r: int, s: int):
            if r < l:
                return
            if out and out[-1][2] == s:
                assert out[-1][1] == l - 1
                out[-1] = (out[-1][0], r, s)
            else:
                out.append((l, r, s))

        for l, r, d in sign_runs(p[1:], w - 1):
            u = r + 1 if r == w - 1 else r
            sl, su = _sgn(eval_binom(p, l)), _sgn(eval_binom(p, u))
            if sl == su:
                push(l, u, sl)
                continue
            assert d != 0
            a, b = l, u
            while a < b:
                mid = (a + b) // 2
                if d * eval_binom(p, mid) >= 0:
                    b = mid
                else:
                    a = mid + 1
            push(l, a - 1, -d)
            if eval_binom(p, a) == 0:
                push(a, a, 0)
                a += 1
            push(a, u, d)
        return out

    candidates = {0, width}
    if width > 0 and len(coeff) > 1:
        for l, r, _ in sign_runs(coeff[1:], width - 1):
            candidates.update((l, r + 1))
    arg = max(candidates, key=lambda i: (eval_binom(coeff, i), -i))
    val = eval_binom(coeff, arg)
    assert val == f(lo + arg)
    return val, lo + arg


def window_score(n: int, k: int, h: int, r: tuple[int, ...], x: int, w: tuple[int, ...], j: int) -> int:
    """Exact tail count given x adverse before window, window w of length m, and j adverse after."""
    m = len(w)
    assert 0 <= x < h and 0 <= j <= n - h - m + 1
    total = 0
    for t in range(m):
        left_len, right_len = h + t - 1, n - h - t
        a_left = x + sum(w[:t])
        a_right = j + sum(w[t + 1 :])
        for p in range(t + 1):
            left = comb(a_left, p) * comb(left_len - a_left, t - p)
            if not left:
                continue
            for q in range(k - t):
                if r[p + q] > t:
                    total += left * comb(a_right, q) * comb(right_len - a_right, k - t - q)
    return total


def short_window_max(n: int, k: int, h: int, r: tuple[int, ...], d=None):
    """Exact sharp tail maximization at c > 0 via the short-window polynomial reduction."""
    assert len(r) == k and 0 <= min(r) <= max(r) <= k and 1 <= h <= n - k
    mono = d is None
    if mono:
        assert tuple(sorted(r)) == tuple(r)
    else:
        assert 0 <= d <= n
    m = max(r)
    if m == 0:
        return 0, None
    S = n - h - m + 1
    best = (-1, None)
    for tail in product((0, 1), repeat=m - 1 if mono else m):
        if mono:
            w = (1,) + tail
            x = h - 1
            v, j = polynomial_max_exact(lambda a: window_score(n, k, h, r, x, w, a), 0, S, k)
        else:
            w = tail
            rem = d - sum(w)
            lo, hi = max(0, rem - S), min(h - 1, rem)
            if lo > hi:
                continue
            v, x = polynomial_max_exact(lambda a: window_score(n, k, h, r, a, w, rem - a), lo, hi, k)
            j = rem - x
        if v > best[0]:
            best = (v, (x, w, j))
    return best


def single_step_1_to_2(n: int, k: int, h: int, tau: int) -> tuple[int, int]:
    """Closed-form O(k log(n+1)) sharp count for r(a) = 1 + 1{a >= tau} on a < k."""
    assert k >= 2 and 1 <= tau < k and 1 <= h <= n - k
    L = n - h - 1

    def val(j: int) -> int:
        return comb(n - h, k) - comb(j, k) + h * sum(comb(j, q) * comb(L - j, k - 1 - q) for q in range(tau - 1, k - 1))

    def diff(j: int) -> int:
        pos = comb(j, tau - 2) * comb(L - 1 - j, k - tau) if tau > 1 else 0
        return h * (pos - comb(j, k - 2)) - comb(j, k - 1)

    if tau == 1:
        return val(0), 0
    lo, hi = k - 2, L
    while lo < hi:
        mid = (lo + hi) // 2
        if diff(mid) > 0:
            lo = mid + 1
        else:
            hi = mid
    return val(lo), lo


def verify_projective_boundary_counterexample() -> dict:
    """Verify both six-unit obstructions to common retained-boundary representation."""
    # (1) Adaptive escalation at d = k = 4 (retaining unit 1 in C2 under table 1112)
    e_adapt = (-1, -2, -3, -4, 10, 20)
    C0, C1, C2 = (1, 2, 3, 4), (1, 4, 5, 6), (1, 3, 4, 5)
    assert set(C0) & set(C1) <= set(C2)
    adapt_violators = {}
    for C in (C0, C1, C2):
        a = sum(e_adapt[i - 1] <= 0 for i in C)
        rank = (1, 1, 1, 2, 0)[a]
        if rank > 0:
            regrets_at_1 = {i: (1 - e_adapt[i - 1]) ** 2 - min(0, e_adapt[i - 1]) ** 2 for i in C}
            assert all(e_adapt[i - 1] > 1 for i, v in regrets_at_1.items() if v == max(regrets_at_1.values()))
            pivot = sorted(C)[rank - 1]
            assert pivot <= 4
            fail = [i for i in range(1, pivot) if i not in C]
        else:
            fail = []
        adapt_violators["".join(map(str, C))] = fail
    assert list(adapt_violators.values()) == [[], [], [2]]

    # (2) Fixed rank-1 all-adverse shutdown at d = k + 1 = 5 (under table 1111)
    e_fixed = (-1, -2, -3, -4, -5, 10)
    F0, F1, F2 = (2, 3, 4, 5), (1, 3, 4, 6), (2, 3, 4, 6)
    assert set(F0) & set(F1) <= set(F2)
    fixed_violators = {}
    for C in (F0, F1, F2):
        a = sum(e_fixed[i - 1] <= 0 for i in C)
        rank = (1, 1, 1, 1, 0)[a]
        if rank > 0:
            regrets_at_1 = {i: (1 - e_fixed[i - 1]) ** 2 - min(0, e_fixed[i - 1]) ** 2 for i in C}
            assert all(e_fixed[i - 1] > 1 for i, v in regrets_at_1.items() if v == max(regrets_at_1.values()))
            pivot = sorted(C)[rank - 1]
            assert pivot <= 5
            fail = [i for i in range(1, pivot) if i not in C]
        else:
            fail = []
        fixed_violators["".join(map(str, C))] = fail
    assert list(fixed_violators.values()) == [[], [], [1]]

    return {"adaptive_1112": adapt_violators, "fixed_1111": fixed_violators}


def run_self_tests() -> dict:
    """Run exhaustive small-n verification and large-scale demonstration."""
    mono_checks = fixed_checks = step_checks = poly_checks = 0
    for n in range(2, 8):
        for k in range(1, min(4, n)):
            mono_tables = list(combinations_with_replacement(range(k + 1), k))
            all_tables = list(product(range(k + 1), repeat=k)) if n <= 6 and k <= 3 else mono_tables
            for h in range(1, n - k + 1):
                draws = []
                for C in combinations(range(n), k):
                    U = [i for i in range(n) if i not in C][h - 1]
                    draws.append((C, U, sum(i < U for i in C)))
                by_table = {r: [0] * (n + 1) for r in all_tables}
                for w in product((0, 1), repeat=n):
                    d = sum(w)
                    ct = Counter()
                    for C, U, t in draws:
                        if any(i > U and w[i] == 0 for i in C):
                            ct[(sum(w[i] for i in C), t)] += 1
                    for r in all_tables:
                        v = sum(cnt for (a, t), cnt in ct.items() if r[a] > t)
                        if v > by_table[r][d]:
                            by_table[r][d] = v
                for r in all_tables:
                    if n <= 6 and k <= 3:
                        for d, truth in enumerate(by_table[r]):
                            got, _ = short_window_max(n, k, h, r, d=d)
                            assert got == truth
                            fixed_checks += 1
                    if tuple(sorted(r)) == r:
                        truth = max(by_table[r])
                        got, _ = short_window_max(n, k, h, r, d=None)
                        assert got == truth
                        mono_checks += 1

    for n in range(3, 25):
        for k in range(2, min(7, n)):
            for h in range(1, n - k + 1):
                for tau in range(1, k):
                    r = tuple(1 + int(a >= tau) for a in range(k))
                    v1, _ = single_step_1_to_2(n, k, h, tau)
                    v2, _ = short_window_max(n, k, h, r, d=None)
                    assert v1 == v2
                    step_checks += 1

    rng = random.Random(20261219)
    for _ in range(400):
        deg = rng.randint(1, 5)
        lo = rng.randint(-10, 10)
        hi = lo + rng.randint(0, 40)
        coeffs = [rng.randint(-6, 6) for _ in range(deg + 1)]
        poly = lambda x, _c=coeffs: sum(c * (x**i) for i, c in enumerate(_c))
        got_v, got_x = polynomial_max_exact(poly, lo, hi, deg)
        best_v = max(poly(x) for x in range(lo, hi + 1))
        first_x = next(x for x in range(lo, hi + 1) if poly(x) == best_v)
        assert (got_v, got_x) == (best_v, first_x)
        poly_checks += 1

    # Benchmark single-step tables at (24, 4, 8) and synthetic 10^12 scaling demonstration.
    bench = {
        "".join(map(str, r)): short_window_max(24, 4, 8, r)[0]
        for r in ((1, 1, 1, 1), (1, 1, 1, 2), (1, 1, 2, 2), (1, 2, 2, 2), (2, 2, 2, 2), (1, 2, 3, 4))
    }
    assert bench == {"1111": 1820, "1112": 3422, "1122": 4697, "1222": 5460, "2222": 5460, "1234": 10296}
    trillion_val, trillion_w = short_window_max(10**12, 4, (10**12) // 3, (1, 1, 1, 2))

    return {
        "projective_boundary_counterexample": verify_projective_boundary_counterexample(),
        "mono_exhaustive_checks": mono_checks,
        "fixed_d_exhaustive_checks": fixed_checks,
        "single_step_checks": step_checks,
        "random_polynomial_checks": poly_checks,
        "n24_k4_h8_benchmark": bench,
        "trillion_unit_demo": {"count": trillion_val, "witness": list(trillion_w)},
    }


if __name__ == "__main__":
    print(json.dumps(run_self_tests(), indent=2))
