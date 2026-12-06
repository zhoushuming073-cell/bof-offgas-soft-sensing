#!/usr/bin/env python3
"""Stage 25: local quadratic frontier near the critical heterogeneity radius.

This is a numerical research script, not a validated interval certificate.
Requires numpy and scipy.
Run:
  python scripts/stage25_critical_heterogeneity.py
  python scripts/stage25_critical_heterogeneity.py --output results/stage25_critical_heterogeneity/summary.json
"""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize

Q0, QTH = 0.30, 0.35
F0, S0 = 0.10, 0.90
KAPPA = S0 - F0
DELTA_CRIT = (QTH - Q0) * KAPPA
P_TRUE = np.array([F0 + KAPPA * Q0,
                   F0 + KAPPA * 0.05,
                   F0 + KAPPA * 0.90])
PI = np.array([0.05, 0.90])
COSTS = np.array([0.30, 0.20, 0.20, 2.0, 2.0])


def local_action_quadratics(y):
    xf, xs, r_minus, r_plus, a_f, a_s, t = map(float, y)
    d_target = ((1.0 - QTH) * (xf + a_f)
                + QTH * (xs + a_s) + KAPPA * t)
    out = [d_target**2 / (P_TRUE[0] * (1.0 - P_TRUE[0]))]
    for pi, r, p in zip(PI, (r_minus, r_plus), P_TRUE[1:]):
        d_proxy = (1.0 - pi) * xf + pi * xs + KAPPA * r
        out.append(d_proxy**2 / (p * (1.0 - p)))
    for pi, r in zip(PI, (r_minus, r_plus)):
        out.append(
            r**2 / (pi * (1.0 - pi))
            + pi * xs**2 / (S0 * (1.0 - S0))
            + (1.0 - pi) * xf**2 / (F0 * (1.0 - F0))
        )
    return np.asarray(out)


def solve_inner(w):
    lam = np.asarray(w) / COSTS

    def objective(y):
        return 0.5 * float(lam @ local_action_quadratics(y))

    result = minimize(
        objective,
        np.array([-0.53, -0.61, 0.34, 0.39, 1.0, 1.0, 0.0]),
        method="SLSQP",
        bounds=[(None, None)] * 4 + [(1.0, None), (1.0, None), (0.0, None)],
        options={"ftol": 1e-13, "maxiter": 3000},
    )
    if not result.success:
        raise RuntimeError(f"Local inner optimization failed: {result.message}")
    return float(result.fun), result.x


def solve_local_game():
    def objective(w):
        return -solve_inner(w)[0]

    result = minimize(
        objective,
        np.array([0.44, 0.10, 0.045, 0.25, 0.165]),
        method="SLSQP",
        bounds=[(1e-8, 1.0)] * 5,
        constraints=[{"type": "eq", "fun": lambda w: np.sum(w) - 1.0}],
        options={"ftol": 1e-12, "maxiter": 3000},
    )
    if not result.success:
        raise RuntimeError(f"Outer local-game optimization failed: {result.message}")
    value, y = solve_inner(result.x)
    return result.x, value, y


def bernoulli_kl(p, x):
    if not 0.0 < x < 1.0:
        return float("inf")
    d = x - p
    return float(p * np.log1p(-d / x) + (1.0 - p) * np.log1p(d / (1.0 - x)))


def categorical_kl(p, x):
    p, x = np.asarray(p, float), np.asarray(x, float)
    mask = p > 0.0
    if np.any(x[mask] <= 0.0):
        return float("inf")
    return float(np.sum(p[mask] * np.log(p[mask] / x[mask])))


def paired_law(pi, f, s):
    return np.array([pi * s, pi * (1.0 - s),
                     (1.0 - pi) * f, (1.0 - pi) * (1.0 - f)])


def exact_action_kls(z, delta):
    q, f, s, pi_minus, pi_plus, u_f, u_s = map(float, z)
    target_f, target_s = f + u_f, s + u_s
    rates = np.array([
        target_f + (target_s - target_f) * q,
        f + (s - f) * pi_minus,
        f + (s - f) * pi_plus,
    ])
    d = [bernoulli_kl(p, x) for p, x in zip(P_TRUE, rates)]
    d.append(categorical_kl(
        paired_law(PI[0], F0, S0), paired_law(pi_minus, f, s)))
    d.append(categorical_kl(
        paired_law(PI[1], F0, S0), paired_law(pi_plus, f, s)))
    return np.asarray(d)


def exact_fixed_design_inner(w, eps):
    delta = DELTA_CRIT - eps
    lam = np.asarray(w) / COSTS

    def objective(z):
        return float(lam @ exact_action_kls(z, delta))

    constraints = [
        {"type": "ineq", "fun": lambda z: z[2] - z[1]},
        {"type": "ineq", "fun": lambda z: 1.0 - z[2]},
        # Target channel probabilities must also satisfy 0 <= f_T <= s_T <= 1.
        {"type": "ineq", "fun": lambda z: z[1] + z[5]},
        {"type": "ineq", "fun": lambda z: z[2] + z[6] - z[1] - z[5]},
        {"type": "ineq", "fun": lambda z: 1.0 - z[2] - z[6]},
    ]
    bounds = [
        (QTH, 1.0), (1e-7, 1.0 - 1e-7), (1e-7, 1.0 - 1e-7),
        (1e-7, 0.10), (0.85, 1.0 - 1e-7),
        (-delta, delta), (-delta, delta),
    ]
    z0 = np.array([QTH, F0, S0, PI[0], PI[1], -delta, -delta])
    result = minimize(
        objective, z0, method="SLSQP", bounds=bounds,
        constraints=constraints,
        options={"ftol": 1e-14, "maxiter": 5000},
    )
    if not result.success:
        raise RuntimeError(f"Exact nonlinear inner optimization failed: {result.message}")
    return float(result.fun), result.x


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", default="")
    args = parser.parse_args()

    w, coefficient, y = solve_local_game()
    normalized = (0.5 * local_action_quadratics(y)) / COSTS
    eps_grid = [1e-2, 5e-3, 2e-3, 1e-3, 5e-4]
    nonlinear = []
    for eps in eps_grid:
        value, z = exact_fixed_design_inner(w, eps)
        nonlinear.append({
            "epsilon": eps,
            "fixed_design_inner_over_epsilon_squared": value / eps**2,
            "optimizer": z.tolist(),
        })

    output = {
        "status": "Numerical local asymptotic candidate; not a global or interval certificate.",
        "critical_heterogeneity_radius": DELTA_CRIT,
        "local_quadratic_coefficient": coefficient,
        "reciprocal_coefficient": 1.0 / coefficient,
        "optimal_expenditure_shares_candidate": w.tolist(),
        "local_optimizer_coordinates_xf_xs_rminus_rplus_af_as_t": y.tolist(),
        "action_cost_normalized_second_order_coefficients": normalized.tolist(),
        "nonlinear_fixed_design_checks": nonlinear,
        "caveats": [
            "SLSQP and floating-point arithmetic are used.",
            "The nonlinear checks hold the candidate local design fixed.",
            "No global least-favourable localization or epi-convergence theorem is proved.",
            "No BOF empirical validation or SCI novelty claim is established.",
        ],
    }
    text = json.dumps(output, indent=2)
    print(text)
    if args.output:
        path = Path(args.output)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(text + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
