#!/usr/bin/env python3
"""Stage 22: numerical five-action characteristic-cost game.

The script computes a saddle-point candidate for a fixed synthetic benchmark.
It does NOT certify global optimality of the nonconvex alternative problem.
Requires numpy and scipy.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import LinearConstraint, differential_evolution, minimize, root


TRUE_THETA = np.array([0.30, 0.10, 0.90, 0.05, 0.90])  # q,f,s,pi_-,pi_+
Q0 = 0.35
COSTS = np.array([0.30, 0.20, 0.20, 2.0, 2.0])
PI_MINUS_MAX = 0.10
PI_PLUS_MIN = 0.85
EPS = 1e-8


def bernoulli_kl(p, x):
    p, x = float(p), float(x)
    if not 0.0 < p < 1.0:
        raise ValueError("The true Bernoulli probability must be interior.")
    if not 0.0 < x < 1.0:
        return float("inf")
    return p * np.log(p / x) + (1.0 - p) * np.log((1.0 - p) / (1.0 - x))


def proxy_rates(theta):
    q, f, s, pi_m, pi_p = map(float, theta)
    kappa = s - f
    return np.array([
        f + kappa * q,
        f + kappa * pi_m,
        f + kappa * pi_p,
    ])


def action_kl(true_theta, alternative_vars):
    """KLs for (T_G,-_G,+_G,-_VG,+_VG).

    alternative_vars=(q',f',kappa',pi_-',pi_+'), with s'=f'+kappa'.
    The paired-action KLs use the exact chain rule for V then G|V.
    """
    q, f, kappa, pi_m, pi_p = map(float, alternative_vars)
    s = f + kappa
    q0, f0, s0, pi_m0, pi_p0 = map(float, true_theta)
    p_true = proxy_rates(true_theta)
    p_alt = np.array([f + kappa * q, f + kappa * pi_m, f + kappa * pi_p])
    d = np.array([bernoulli_kl(p_true[j], p_alt[j]) for j in range(3)])
    d_m = (
        bernoulli_kl(pi_m0, pi_m)
        + pi_m0 * bernoulli_kl(s0, s)
        + (1.0 - pi_m0) * bernoulli_kl(f0, f)
    )
    d_p = (
        bernoulli_kl(pi_p0, pi_p)
        + pi_p0 * bernoulli_kl(s0, s)
        + (1.0 - pi_p0) * bernoulli_kl(f0, f)
    )
    return np.r_[d, d_m, d_p]


def central_gradient(fun, x, step=2e-6):
    x = np.asarray(x, dtype=float)
    grad = np.zeros_like(x)
    for j in range(len(x)):
        h = step * max(1.0, abs(x[j]))
        xp, xm = x.copy(), x.copy()
        xp[j] += h
        xm[j] -= h
        grad[j] = (fun(xp) - fun(xm)) / (2.0 * h)
    return grad


def solve_saddle_candidate(seed=20261206):
    bounds = [
        (Q0, 1.0 - EPS),
        (EPS, 1.0 - EPS),
        (EPS, 1.0 - EPS),
        (EPS, PI_MINUS_MAX),
        (PI_PLUS_MIN, 1.0 - EPS),
    ]
    channel_constraint = LinearConstraint(
        np.array([[0.0, 1.0, 1.0, 0.0, 0.0]]), -np.inf, 1.0 - EPS
    )

    def pure_minmax(x):
        return float(np.max(action_kl(TRUE_THETA, x) / COSTS))

    de = differential_evolution(
        pure_minmax,
        bounds,
        constraints=(channel_constraint,),
        seed=seed,
        tol=1e-10,
        popsize=16,
        maxiter=1800,
        polish=False,
        workers=1,
    )
    alt0 = de.x.copy()

    # Initial expenditure shares from the Stage 20 local Fisher design.
    w0 = np.array([0.44067175, 0.11280478, 0.03780497, 0.27114243, 0.13757606])
    w0 /= w0.sum()
    t0 = float(np.max(action_kl(TRUE_THETA, alt0) / COSTS))
    y0 = np.r_[alt0[1:], w0, t0]

    def equations(y):
        f, kappa, pi_m, pi_p = y[:4]
        w = y[4:9]
        t = y[9]
        alt = np.array([Q0, f, kappa, pi_m, pi_p])
        equalizer = action_kl(TRUE_THETA, alt) / COSTS - t

        def weighted_kl(z):
            alt_z = np.array([Q0, z[0], z[1], z[2], z[3]])
            return float((w / COSTS) @ action_kl(TRUE_THETA, alt_z))

        nuisance_gradient = central_gradient(weighted_kl, y[:4])
        return np.r_[equalizer, nuisance_gradient, np.sum(w) - 1.0]

    fit = root(equations, y0, method="hybr", options={"xtol": 1e-10})
    if not fit.success and np.linalg.norm(equations(fit.x)) > 1e-7:
        raise RuntimeError(f"Saddle KKT solve failed: {fit.message}")

    f, kappa, pi_m, pi_p = fit.x[:4]
    w = fit.x[4:9]
    t = fit.x[9]
    alt = np.array([Q0, f, kappa, pi_m, pi_p])
    s = f + kappa
    if np.any(w <= 0) or abs(w.sum() - 1.0) > 1e-7 or f + kappa > 1.0:
        raise RuntimeError("KKT candidate violates the interior saddle constraints.")

    hq = 1e-6
    def weighted_full(q):
        return float((w / COSTS) @ action_kl(TRUE_THETA, [q, f, kappa, pi_m, pi_p]))
    q_gradient = (weighted_full(Q0 + hq) - weighted_full(Q0)) / hq

    coef = w / COSTS
    def inner_objective(x):
        return float(coef @ action_kl(TRUE_THETA, x))

    local = minimize(
        inner_objective,
        alt,
        method="SLSQP",
        bounds=bounds,
        constraints=[{"type": "ineq", "fun": lambda x: 1.0 - x[1] - x[2]}],
        options={"ftol": 1e-14, "maxiter": 3000},
    )
    rng = np.random.default_rng(seed)
    starts = [alt.copy()]
    for _ in range(20):
        q = rng.uniform(Q0, 0.95)
        f0 = rng.uniform(0.01, 0.30)
        k0 = rng.uniform(0.05, min(0.95, 1.0 - f0))
        pm = rng.uniform(0.005, PI_MINUS_MAX)
        pp = rng.uniform(PI_PLUS_MIN, 0.995)
        starts.append(np.array([q, f0, k0, pm, pp]))
    multi_values = []
    for start in starts:
        res = minimize(
            inner_objective,
            start,
            method="SLSQP",
            bounds=bounds,
            constraints=[{"type": "ineq", "fun": lambda x: 1.0 - x[1] - x[2]}],
            options={"ftol": 1e-12, "maxiter": 1500},
        )
        if res.success:
            multi_values.append(float(res.fun))

    d = action_kl(TRUE_THETA, alt)
    normalized = d / COSTS
    sample_shares = (w / COSTS) / np.sum(w / COSTS)
    average_cost = float(sample_shares @ COSTS)
    residual = float(np.linalg.norm(equations(fit.x)))
    return {
        "true_parameter_q_f_s_pi_minus_pi_plus": TRUE_THETA.tolist(),
        "q0": Q0,
        "purity_bounds": {"pi_minus": [0.0, PI_MINUS_MAX], "pi_plus": [PI_PLUS_MIN, 1.0]},
        "action_order": ["target_proxy", "negative_proxy", "positive_proxy", "negative_paired_VG", "positive_paired_VG"],
        "costs": COSTS.tolist(),
        "alternative_saddle_candidate_q_f_kappa_pi_minus_pi_plus": alt.tolist(),
        "alternative_saddle_candidate_q_f_s_pi_minus_pi_plus": [Q0, f, s, pi_m, pi_p],
        "expenditure_shares": w.tolist(),
        "sample_shares": sample_shares.tolist(),
        "average_cost_per_acquired_observation": average_cost,
        "action_kl": d.tolist(),
        "cost_normalized_action_kl": normalized.tolist(),
        "candidate_rate": float(t),
        "candidate_characteristic_cost": float(1.0 / t),
        "candidate_information_per_observation": float(average_cost * t),
        "one_sided_q_boundary_derivative": float(q_gradient),
        "kkt_residual_norm": residual,
        "pure_minmax_differential_evolution_value": float(de.fun),
        "inner_best_response_slsqp_value": float(local.fun),
        "inner_multistart_successes": len(multi_values),
        "inner_multistart_best": min(multi_values) if multi_values else None,
        "inner_multistart_worst": max(multi_values) if multi_values else None,
        "global_optimality_status": "NOT CERTIFIED: differential evolution and multistart SLSQP are numerical diagnostics; the five-action alternative set is nonconvex.",
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", default="")
    args = parser.parse_args()
    result = solve_saddle_candidate()
    result["status"] = "synthetic five-action characteristic-game saddle candidate; no BOF validation; no global optimality certificate"
    result["prior_art"] = {
        "sequential_framework": "Degenne and Serre (2026), Theorem 6.9 and Proposition 6.14, finite-alphabet case",
        "weighted_cost_handling": "expenditure-share normalization; model-specific cost design, not a new general theorem",
        "closest_selective_adjudication_prior": "Ham et al. (2026), SCALE, arXiv:2609.28859",
    }
    result["local_fisher_comparison"] = {
        "stage20_local_cost_coefficient_per_log_alpha": 433.33497265838173,
        "stage20_local_profile_KL_cost_coefficient_per_log_alpha": 447.9061139181007,
        "numerical_saddle_candidate_cost_coefficient_per_log_alpha": result["candidate_characteristic_cost"],
        "relative_cost_reduction_vs_stage20_local_profile_design": 1.0 - result["candidate_characteristic_cost"] / 447.9061139181007,
    }
    output = json.dumps(result, indent=2)
    print(output)
    if args.output:
        path = Path(args.output)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(output + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
