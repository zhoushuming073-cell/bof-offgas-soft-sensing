"""Stage 25: bounded-purity proxy certification under cohort channel drift."""
import numpy as np
from scipy.optimize import brentq, linprog


def critical_drift_closed(p, q0, pi_minus_max):
    """Exact L-infinity drift radius; requires 0<=p-<=pT<q0, pT<=p+, pi-<q0."""
    p_t, p_m, p_p = map(float, p)
    if not (0 <= p_m <= p_t < q0 < 1 and p_t <= p_p <= 1):
        raise ValueError("Need 0<=p_minus<=p_target<q0 and p_target<=p_plus<=1.")
    if not (0 <= pi_minus_max < q0):
        raise ValueError("Need pi_minus_max < q0.")
    f_star = max(0.0, p_t - q0 * (p_p - p_m) / (1 - pi_minus_max))
    s_star = (p_t - (1 - q0) * f_star) / q0
    return max(0.0, p_p - s_star), f_star


def _base(q0, pi_m, pi_p, delta=0.0):
    # Variables: fT,sT,zT,fM,sM,zM,fP,sP,zP; z_j=(s_j-f_j)*rho_j.
    A, b = [], []

    def add(coef, rhs=0.0):
        A.append(np.asarray(coef, dtype=float))
        b.append(float(rhs))

    # s_j >= f_j
    for f, s in ((0, 1), (3, 4), (6, 7)):
        r = np.zeros(9)
        r[f], r[s] = 1.0, -1.0
        add(r)

    # Target q0 <= rho_T <= 1
    r = np.zeros(9)
    r[2], r[1], r[0] = 1.0, -1.0, 1.0
    add(r)
    r = np.zeros(9)
    r[1], r[0], r[2] = q0, -q0, -1.0
    add(r)

    # Negative anchor: 0 <= rho_- <= pi_m
    r = np.zeros(9)
    r[5], r[4], r[3] = 1.0, -pi_m, pi_m
    add(r)

    # Positive anchor: pi_p <= rho_+ <= 1
    r = np.zeros(9)
    r[8], r[7], r[6] = 1.0, -1.0, 1.0
    add(r)
    r = np.zeros(9)
    r[8], r[7], r[6] = -1.0, pi_p, -pi_p
    add(r)

    # Drift in false-positive and sensitivity rates, both directions.
    for f, s in ((3, 4), (6, 7)):
        r = np.zeros(9)
        r[f], r[0] = 1.0, -1.0
        add(r, delta)
        r = np.zeros(9)
        r[0], r[f] = 1.0, -1.0
        add(r, delta)
        r = np.zeros(9)
        r[s], r[1] = 1.0, -1.0
        add(r, delta)
        r = np.zeros(9)
        r[1], r[s] = 1.0, -1.0
        add(r, delta)

    return np.asarray(A), np.asarray(b)


def critical_drift_lp(p, q0, pi_m, pi_p=0.9):
    """Independent LP oracle for the closed-form critical drift radius."""
    A0, b0 = _base(q0, pi_m, pi_p, 0.0)
    A = []
    for i, row in enumerate(A0):
        rr = np.zeros(10)
        rr[:9] = row
        if i >= len(A0) - 8:
            rr[9] = -1.0
        A.append(rr)

    Aeq, beq = [], []
    for f, z, pj in ((0, 2, p[0]), (3, 5, p[1]), (6, 8, p[2])):
        r = np.zeros(10)
        r[f], r[z] = 1.0, 1.0
        Aeq.append(r)
        beq.append(pj)

    c = np.zeros(10)
    c[9] = 1.0
    out = linprog(
        c,
        A_ub=np.asarray(A),
        b_ub=b0,
        A_eq=np.asarray(Aeq),
        b_eq=np.asarray(beq),
        bounds=[(0.0, 1.0)] * 9 + [(0.0, None)],
        method="highs",
    )
    if not out.success:
        raise RuntimeError(out.message)
    return float(out.fun)


def kl(p, x):
    """Bernoulli KL divergence kl(p || x), for interior p and x."""
    return p * np.log(p / x) + (1 - p) * np.log((1 - p) / (1 - x))


def inv_kl(p, cost, t):
    """Solve kl(p,x)=cost*t on both sides of p."""
    if t <= 0:
        return p, p
    tiny = 1e-14
    lo = brentq(lambda x: kl(p, x) - cost * t, tiny, p, xtol=5e-15)
    hi = brentq(lambda x: kl(p, x) - cost * t, p, 1 - tiny, xtol=5e-15)
    return lo, hi


def false_safe_intersects(box, q0, pi_m, pi_p, delta):
    """LP test: does the product box intersect the observable false-safe polytope?"""
    A, b = _base(q0, pi_m, pi_p, delta)
    for (f, z), (lo, hi) in zip(((0, 2), (3, 5), (6, 8)), box):
        r = np.zeros(9)
        r[f], r[z] = 1.0, 1.0
        A = np.vstack((A, r, -r))
        b = np.r_[b, hi, -lo]
    out = linprog(
        np.zeros(9),
        A_ub=A,
        b_ub=b,
        bounds=[(0.0, 1.0)] * 9,
        method="highs",
    )
    return out.success


def global_rate(p, costs, q0, pi_m, pi_p, delta, iterations=42):
    """Compute D*(p;delta) by inverse-KL bisection and LP feasibility.

    This is a floating-point research implementation, not a validated
    interval-arithmetic certificate.
    """
    if false_safe_intersects([(x, x) for x in p], q0, pi_m, pi_p, delta):
        return 0.0

    # Common-channel unsafe witness: f=.1, s=.9, rho_T=q0, rho_-=0, rho_+=1.
    alt = (0.1 + 0.8 * q0, 0.1, 0.9)
    lo = 0.0
    hi = max(kl(x, y) / c for x, y, c in zip(p, alt, costs))
    for _ in range(iterations):
        mid = 0.5 * (lo + hi)
        box = [inv_kl(x, c, mid) for x, c in zip(p, costs)]
        if false_safe_intersects(box, q0, pi_m, pi_p, delta):
            hi = mid
        else:
            lo = mid
    return 0.5 * (lo + hi)


def halfspace_rate(p_t, p_p, q0, delta, c_t=1.0, c_p=1.0):
    """Rate when the active least-favourable face is p_plus'-p_target'/q0=delta."""
    if delta >= p_p - p_t / q0:
        return 0.0

    def boundary(t):
        _, u_t = inv_kl(p_t, c_t, t)
        l_p, _ = inv_kl(p_p, c_p, t)
        return l_p - u_t / q0 - delta

    hi = 1.0
    while boundary(hi) > 0:
        hi *= 2
    return brentq(boundary, 0.0, hi, xtol=5e-15)


def near_critical_constant(p_t, p_p, q0, c_t=1.0, c_p=1.0):
    """C in D*(delta) ~ C*(delta_star-delta)^2 for the active two-stream face."""
    denom = np.sqrt(c_p * p_p * (1 - p_p)) + np.sqrt(c_t * p_t * (1 - p_t)) / q0
    return 1.0 / (2.0 * denom * denom)


def self_test(seed=20261206, n_random=250):
    rng = np.random.default_rng(seed)
    max_error = 0.0
    for _ in range(n_random):
        q0 = float(rng.uniform(0.08, 0.9))
        pi_m = float(rng.uniform(0.001, min(0.1, q0 - 0.001)))
        p_t = float(rng.uniform(0.005, q0 - 0.0001))
        p_m = float(rng.uniform(0.0001, p_t))
        p_p = float(rng.uniform(p_t + 0.0001, 0.999))
        pi_p = float(rng.uniform(0.5, 1.0))
        p = (p_t, p_m, p_p)
        closed, _ = critical_drift_closed(p, q0, pi_m)
        lp_value = critical_drift_lp(p, q0, pi_m, pi_p)
        max_error = max(max_error, abs(closed - lp_value))

    assert max_error < 1e-8, max_error

    p = (0.20, 0.01, 0.90)
    q0, pi_m, pi_p = 0.25, 0.10, 0.90
    costs = (1.0, 1.0, 1.0)
    delta_star, _ = critical_drift_closed(p, q0, pi_m)
    assert abs(delta_star - 0.10) < 1e-12

    for delta, target in ((0.0, 0.0013099), (0.05, 0.00033646), (0.09, 0.00001377)):
        d = global_rate(p, costs, q0, pi_m, pi_p, delta)
        h = halfspace_rate(p[0], p[2], q0, delta)
        assert abs(d - h) < max(2e-8, 2e-3 * h), (delta, d, h)
        assert abs(d - target) < max(3e-7, 3e-2 * target), (delta, d, target)

    print(f"random LP/closed-form max error: {max_error:.3e}")
    print(f"critical drift radius: {delta_star:.6f}")
    print(f"near-critical quadratic constant: {near_critical_constant(p[0], p[2], q0):.9f}")
    print("delta, D*, 1/D*")
    for delta in (0.0, 0.05, 0.09, 0.095, 0.099):
        d = global_rate(p, costs, q0, pi_m, pi_p, delta)
        print(f"{delta:.3f}, {d:.12g}, {1.0/d:.6g}")


if __name__ == "__main__":
    self_test()
