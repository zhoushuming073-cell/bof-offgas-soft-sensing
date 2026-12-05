"""Stage 9: compare three acquisition schemes under one joint law.

Run: python scripts/stage9_joint_observation_comparison.py
Dependencies: NumPy, SciPy.
All distributions are synthetic. LP values are exact for the finite set of
three alternatives included here, not a global BOF minimax cost.
"""
import numpy as np
from scipy.optimize import linprog

# Tensor axes are (C, V, Z), each binary. D = 2 Z - 1 in [-1, 1].
PAIRS = [(0, 0), (0, 1), (1, 0), (1, 1)]  # (V,Z) order
P_VZ = np.array([0.10, 0.30, 0.20, 0.40])
P_C1_GIVEN_VZ = np.array([0.10, 0.30, 0.70, 0.90])


def build_from_vz(vz, c_given_vz=P_C1_GIVEN_VZ):
    out = np.zeros((2, 2, 2), dtype=float)
    for mass, pc, (v, z) in zip(vz, c_given_vz, PAIRS):
        out[0, v, z] = mass * (1.0 - pc)
        out[1, v, z] = mass * pc
    return out


def marginal(p, keep_axes):
    drop = tuple(axis for axis in range(3) if axis not in keep_axes)
    return p.sum(axis=drop)


def kl(p, q):
    p = np.asarray(p, dtype=float)
    q = np.asarray(q, dtype=float)
    mask = p > 0
    if np.any(q[mask] <= 0):
        return float("inf")
    value = float(np.sum(p[mask] * np.log(p[mask] / q[mask])))
    return max(0.0, value) if value > -1e-12 else value


def bern_mean(p, axis):
    return float(marginal(p, (axis,))[1])


def conditional_d_mean_given_v0(p):
    vz = marginal(p, (1, 2))
    p_z1_v0 = vz[0, 1] / vz[0].sum()
    return 2.0 * p_z1_v0 - 1.0


def solve_lp(info, costs):
    """min c'x subject to info @ x >= 1, x >= 0."""
    return linprog(
        np.asarray(costs, dtype=float),
        A_ub=-np.asarray(info, dtype=float),
        b_ub=-np.ones(info.shape[0]),
        bounds=[(0.0, None)] * len(costs),
        method="highs",
    )


def main():
    P = build_from_vz(P_VZ)

    # Q1: risk-null alternative, retaining C|VZ.
    Q1 = build_from_vz(np.array([0.20, 0.20, 0.30, 0.30]))

    # Q2: structural failure. It preserves all univariate marginals C,V,Z,
    # but changes the V-Z association and therefore E[D|V=0].
    Q2 = build_from_vz(np.array([0.02, 0.38, 0.28, 0.32]))

    # Q3: calibration failure. Change P(C=1) to .65 while preserving P(V,Z|C).
    p_c = marginal(P, (0,))
    q_c = np.array([0.35, 0.65])
    Q3 = np.zeros_like(P)
    for c in (0, 1):
        Q3[c] = q_c[c] * P[c] / p_c[c]

    alternatives = [Q1, Q2, Q3]
    names = ["risk_null_Q1", "structure_failure_Q2", "calibration_failure_Q3"]

    # KL orientation: D_KL(P_good || Q_alternative).
    kl_c = np.array([kl(marginal(P, (0,)), marginal(q, (0,))) for q in alternatives])
    kl_v = np.array([kl(marginal(P, (1,)), marginal(q, (1,))) for q in alternatives])
    kl_z = np.array([kl(marginal(P, (2,)), marginal(q, (2,))) for q in alternatives])
    kl_vz = np.array([kl(marginal(P, (1, 2)), marginal(q, (1, 2))) for q in alternatives])
    kl_full = np.array([kl(P, q) for q in alternatives])

    # Scheme I: separate C,V,Z actions from independent units.
    info_sep = np.column_stack([kl_c, kl_v, kl_z])
    costs_sep = np.array([0.20, 0.10, 1.00])
    res_sep = solve_lp(info_sep, costs_sep)

    # Scheme II: C separately; each risk-label unit also returns paired (V,Z).
    info_reuse = np.column_stack([kl_c, kl_vz])
    costs_reuse = np.array([0.20, 1.00])
    res_reuse = solve_lp(info_reuse, costs_reuse)

    # Scheme III: one acquisition returns the complete (C,V,Z) tuple.
    bundle_cost = 0.20
    info_bundle = kl_full[:, None]
    res_bundle = solve_lp(info_bundle, [bundle_cost])

    print("GOOD distribution")
    print({
        "m=E[C]": bern_mean(P, 0),
        "q=P(V=1)": bern_mean(P, 1),
        "P(Z=1)": bern_mean(P, 2),
        "Delta=E[2Z-1]": 2 * bern_mean(P, 2) - 1,
        "mu0=E[D|V=0]": conditional_d_mean_given_v0(P),
    })
    print("ALTERNATIVES")
    for name, q in zip(names, alternatives):
        print(name, {
            "m": bern_mean(q, 0),
            "q": bern_mean(q, 1),
            "P(Z=1)": bern_mean(q, 2),
            "Delta": 2 * bern_mean(q, 2) - 1,
            "mu0": conditional_d_mean_given_v0(q),
        })

    print("KL rows=alternatives; scheme I columns [C,V,Z]:\n", info_sep)
    print("KL scheme II columns [C,VZ]:\n", info_reuse)
    print("KL scheme III column [CVD]:\n", info_bundle)
    print("Joint KL vs sum of univariate KLs:")
    for name, full, uni_sum in zip(names, kl_full, kl_c + kl_v + kl_z):
        print(name, {"joint": float(full), "sum_univariate": float(uni_sum)})

    print("LP RESULTS")
    print("scheme I feasible:", res_sep.success, "status:", res_sep.message)
    if res_sep.success:
        print("scheme I cost/allocation:", res_sep.fun, res_sep.x)
    print("scheme II cost/allocation:", res_reuse.fun, res_reuse.x)
    print("scheme II information:", info_reuse @ res_reuse.x)
    print("scheme III cost/allocation:", res_bundle.fun, res_bundle.x)
    print("scheme III information:", info_bundle @ res_bundle.x)

    break_even = res_reuse.fun / res_bundle.x[0]
    print("bundle cost break-even vs scheme II:", break_even)
    print("saving of scheme III vs scheme II:", 1.0 - res_bundle.fun / res_reuse.fun)

    # Regression checks for the non-identification and LP claims.
    assert np.allclose(kl_c[1], 0.0, atol=1e-12)
    assert np.allclose(kl_v[1], 0.0, atol=1e-12)
    assert np.allclose(kl_z[1], 0.0, atol=1e-12)
    assert kl_vz[1] > 0.1
    assert not res_sep.success
    assert res_reuse.success and res_bundle.success
    assert np.all(info_reuse @ res_reuse.x >= 1.0 - 1e-8)
    assert np.all(info_bundle @ res_bundle.x >= 1.0 - 1e-8)


if __name__ == "__main__":
    main()
