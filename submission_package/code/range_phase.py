"""Exact bounded residual-range phase diagram and counterexamples (Theorem 4 & Corollary 1).

Verifies:
  1. The four-regime staircase (0, T, B_1, B_0) for k >= 3 and three-regime law for k = 2
     under equal Q_i = Q > 0 and parallel nonzero residuals e_i = theta_i u_i.
  2. Exact rational witnesses for (n, k, h, c) = (24, 4, 8, 1/100) across all three active
     plateaus (R = 1, R = 1.1, R = 1617) plus sensitivity of the top witness.
  3. Non-monotonicity of K(c) in c > 0 with unique global minimum K_min ~ 44.96706 at c* ~ 0.60509.
  4. Exact counterexamples showing both equal Q_i and parallel residuals are indispensable.

Only Python standard library modules are required.
"""

from fractions import Fraction
from itertools import combinations
from math import comb, sqrt
import json

from exact_arbiter import ExactPanelOracle


def range_thresholds(c: float) -> tuple[float, float, float, float]:
    """Return (beta, rho, M, K) for positive tolerance c > 0."""
    assert c > 0.0
    beta = c / (sqrt(1.0 + c) + 1.0)
    gamma = beta + 2.0
    rho = beta + sqrt(beta * beta + 2.0 * beta)
    M = max(1.0, rho)
    K = 2.0 * gamma * (beta + gamma) * M / beta
    return beta, rho, M, K


def plateau_values(n: int, k: int, h: int) -> tuple[int, int, int]:
    """Return (T, B_1, B_0) for r_*(a) = 1 + 1{a = k-1} on a < k."""
    T = comb(n - h, k)
    L = n - h - 1
    if k == 2:
        return T, T + h * L, T + h * L
    B1 = T + max(h * comb(j, k - 2) * (L - j) - comb(j + 1, k) for j in range(k - 2, L + 1))
    B0 = T + max(h * comb(j, k - 2) * (L - j) - comb(j, k) for j in range(k - 2, L + 1))
    return T, B1, B0


def sharp_bounded_range_count(n: int, k: int, h: int, c: float, R: float) -> int:
    """Exact Theorem 4 sharp breach tail count under equal Q and parallel nonzero residuals."""
    assert n > k >= 2 and 1 <= h <= n - k and c > 0 and R >= 1.0
    beta, rho, M, K = range_thresholds(c)
    T, B1, B0 = plateau_values(n, k, h)
    if R <= beta:
        return 0
    if k == 2:
        return T if R <= rho else T + h * (n - h - 1)
    if R <= M:
        return T
    if R <= K:
        return B1
    return B0


def minimize_K_over_c() -> tuple[float, float]:
    """Locate the unique global minimum of K(c) for c > 0 via golden-section search on s = 1 + rho."""
    # For c >= 9/16, s = 1 + rho >= 2 and K/2 = s^2 + 3s + 5 + 8/(s-1) - 1/s.
    def k_of_s(s: float) -> float:
        return 2.0 * (s * s + 3.0 * s + 5.0 + 8.0 / (s - 1.0) - 1.0 / s)

    a, b = 2.0, 5.0
    phi = (sqrt(5.0) - 1.0) / 2.0
    c1 = b - phi * (b - a)
    c2 = a + phi * (b - a)
    for _ in range(120):
        if k_of_s(c1) < k_of_s(c2):
            b, c2 = c2, c1
            c1 = b - phi * (b - a)
        else:
            a, c1 = c1, c2
            c2 = a + phi * (b - a)
    s_star = 0.5 * (a + b)
    beta_star = (s_star - 1.0) ** 2 / (2.0 * s_star)
    c_star = (beta_star + 1.0) ** 2 - 1.0
    k_star = k_of_s(s_star)
    return c_star, k_star


def verify_rational_witnesses_24_4_8() -> dict:
    """Verify exact rational witnesses at (n, k, h, c) = (24, 4, 8, 1/100) using ExactPanelOracle."""
    c = Fraction(1, 100)
    scale = Fraction(1, 5000)

    def eval_thetas(thetas) -> int:
        B = [t * t for t in thetas]
        A = list(thetas)
        Q = [Fraction(1)] * len(thetas)
        oracle = ExactPanelOracle(B, A, Q, c)
        return sum(oracle.classify(C)[0][8] >= 8 for C in combinations(range(len(thetas)), 4))

    w_r1 = [Fraction(-1) * scale] * 8 + [Fraction(1) * scale] * 16
    w_mid = (
        [Fraction(-1) * scale] * 8
        + [Fraction(-101, 100) * scale]
        + [Fraction(-102, 100) * scale] * 9
        + [Fraction(11, 10) * scale] * 6
    )
    w_top = (
        [Fraction(-1) * scale] * 8
        + [Fraction(4022, 1000) * scale]
        + [Fraction(-1617) * scale] * 9
        + [Fraction(1617) * scale] * 6
    )
    w_near = (
        [Fraction(-1) * scale] * 8
        + [Fraction(4021, 1000) * scale]
        + [Fraction(-1617) * scale] * 9
        + [Fraction(1617) * scale] * 6
    )

    counts = {
        "R_1": eval_thetas(w_r1),
        "R_1.1": eval_thetas(w_mid),
        "R_1617_top": eval_thetas(w_top),
        "R_1617_perturbed_pivot": eval_thetas(w_near),
    }
    assert counts == {"R_1": 1820, "R_1.1": 3338, "R_1617_top": 3422, "R_1617_perturbed_pivot": 3338}
    return counts


def verify_restriction_counterexamples() -> dict:
    """Verify exact counterexamples to dropping either parallelism or equal Q_i."""
    # Counterexample 1: drop parallelism while retaining equal Q_i = 1 and R = 1 (n=4, k=3, h=1, c=0.01).
    thetas = [Fraction(-1, 10), Fraction(-1, 10), Fraction(-1, 10), Fraction(1, 10)]
    sigmas = [Fraction(0), Fraction(5, 100), Fraction(1, 10), Fraction(0)]
    B1 = [t * t + s * s for t, s in zip(thetas, sigmas)]
    A1 = list(thetas)
    Q1 = [Fraction(1)] * 4
    o1 = ExactPanelOracle(B1, A1, Q1, Fraction(1, 100))
    cnt1 = sum(o1.classify(C)[0][8] >= 1 for C in combinations(range(4), 3))
    assert cnt1 == 2 > comb(4 - 1, 3)  # Exceeds parallel-model bound T = 1.

    # Counterexample 2: drop equal Q_i while retaining parallelism and R = 1 (n=3, k=2, h=1, c=1.25).
    th2 = [Fraction(-1, 4), Fraction(-1, 4), Fraction(1, 4)]
    Q2 = [Fraction(1), Fraction(1), Fraction(6)]
    B2 = [q * t * t for q, t in zip(Q2, th2)]
    A2 = [q * t for q, t in zip(Q2, th2)]
    o2 = ExactPanelOracle(B2, A2, Q2, Fraction(5, 4))
    cnt2 = sum(o2.classify(C)[0][8] >= 1 for C in combinations(range(3), 2))
    assert cnt2 == 2 > comb(3 - 1, 2)  # Exceeds equal-Q bound T = 1 (since c = 1.25 >= 9/16).

    return {
        "drop_parallelism_breach_draws": cnt1,
        "drop_parallelism_parallel_bound": comb(3, 3),
        "drop_equal_Q_breach_draws": cnt2,
        "drop_equal_Q_equalQ_bound": comb(2, 2),
    }


def run_self_tests() -> dict:
    c_star, k_star = minimize_K_over_c()
    assert abs(c_star - 0.60508573) < 1e-6 and abs(k_star - 44.96705899) < 1e-6
    _, _, _, k01 = range_thresholds(0.01)
    assert abs(k01 - 1616.00999993812) < 1e-7

    # Confirm non-monotonic traversal B_1 -> B_0 -> B_1 -> T -> 0 at R = 100 for (24, 4, 8).
    seq = [sharp_bounded_range_count(24, 4, 8, c_val, 100.0) for c_val in (0.01, 0.5, 50.0, 3000.0, 20000.0)]
    assert seq == [3338, 3422, 3338, 1820, 0], seq

    return {
        "K_at_c_0.01": round(k01, 6),
        "K_global_min": {"c_star": round(c_star, 6), "K_min": round(k_star, 6)},
        "non_monotone_slice_R100": seq,
        "rational_witnesses": verify_rational_witnesses_24_4_8(),
        "counterexamples": verify_restriction_counterexamples(),
    }


if __name__ == "__main__":
    print(json.dumps(run_self_tests(), indent=2))
