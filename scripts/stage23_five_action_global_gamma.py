#!/usr/bin/env python3
"""Stage 23: five-action global characteristic-rate game at q0=0.32.

This script computes a reproducible numerical saddle candidate, not a
certified global optimum. It also checks endpoint-purity necessity pairs
and the joint-identification argument for the two paired adjudication arms.

Requires numpy and scipy.
Run:
  python scripts/stage23_five_action_global_gamma.py
  python scripts/stage23_five_action_global_gamma.py --output results/stage23_five_action_global_gamma/summary.json
"""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import LinearConstraint, differential_evolution, minimize, root

TRUE_THETA = np.array([0.30, 0.10, 0.90, 0.05, 0.90])  # q, f, s, pi_-, pi_+
Q0 = 0.32
COSTS = np.array([0.30, 0.20, 0.20, 2.0, 2.0])
PI_MINUS_MAX = 0.10
PI_PLUS_MIN = 0.85
EPS = 1e-8
SEED = 20261206
INNER_STARTS = 100


def bernoulli_kl(p, q):
    p, q = float(p), float(q)
    if p == 0.0:
        return -np.log1p(-q)
    if p == 1.0:
        return -np.log(q)
    if not (0.0 < p < 1.0):
        raise ValueError("The true Bernoulli probability must be interior.")
    if not (0.0 < q < 1.0):
        return float("inf")
    return p * np.log(p / q) + (1.0 - p) * np.log((1.0 - p) / (1.0 - q))


def categorical_kl(p, q):
    p, q = np.asarray(p, float), np.asarray(q, float)
    mask = p > 0.0
    if np.any(q[mask] <= 0.0):
        return float("inf")
    return float(np.sum(p[mask] * np.log(p[mask] / q[mask])))


def proxy_rates(theta):
    q, f, s, pi_m, pi_p = map(float, theta)
    kappa = s - f
    return np.array([f + kappa * q, f + kappa * pi_m, f + kappa * pi_p])


def paired_law(pi, f, s):
    return np.array([
        pi * s,
        pi * (1.0 - s),
        (1.0 - pi) * f,
        (1.0 - pi) * (1.0 - f),
    ])


def observable_summary(theta):
    rates = proxy_rates(theta)
    return {
        "proxy_rates_T_minus_plus": rates.tolist(),
        "negative_paired_law_VG": paired_law(theta[3], theta[1], theta[2]).tolist(),
        "positive_paired_law_VG": paired_law(theta[4], theta[1], theta[2]).tolist(),
    }


def action_kl(alternative):
    """KLs for (T_G, -_G, +_G, -_VG, +_VG).

    alternative=(q', f', kappa', pi_-', pi_+'), s'=f'+kappa'.
    """
    q, f, kappa, pi_m, pi_p = map(float, alternative)
    s = f + kappa
    q0, f0, s0, pi_m0, pi_p0 = map(float, TRUE_THETA)
    p_true = proxy_rates(TRUE_THETA)
    p_alt = np.array([
        f + kappa * q,
        f + kappa * pi_m,
        f + kappa * pi_p,
    ])
    d_proxy = np.array([
        bernoulli_kl(p_true[j], p_alt[j]) for j in range(3)
    ])
    d_minus = (
        bernoulli_kl(pi_m0, pi_m)
        + pi_m0 * bernoulli_kl(s0, s)
        + (1.0 - pi_m0) * bernoulli_kl(f0, f)
    )
    d_plus = (
        bernoulli_kl(pi_p0, pi_p)
        + pi_p0 * bernoulli_kl(s0, s)
        + (1.0 - pi_p0) * bernoulli_kl(f0, f)
    )
    return np.r_[d_proxy, d_minus, d_plus]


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


def categorical_necessity():
    safe_pos = np.array([0.30, 0.10, 0.90, 0.00, 0.90])
    unsafe_pos = np.array([0.32, 0.10, 0.85, 0.00, 0.96])
    sp, up = observable_summary(safe_pos), observable_summary(unsafe_pos)
    dplus = categorical_kl(
        sp["positive_paired_law_VG"], up["positive_paired_law_VG"]
    )

    safe_neg = np.array([0.30, 0.10, 0.90, 0.05, 1.00])
    f_alt = (0.34 - 0.90 * Q0) / (1.0 - Q0)
    pi_minus_alt = (0.14 - f_alt) / (0.90 - f_alt)
    unsafe_neg = np.array([Q0, f_alt, 0.90, pi_minus_alt, 1.00])
    sn, un = observable_summary(safe_neg), observable_summary(unsafe_neg)
    dminus = categorical_kl(
        sn["negative_paired_law_VG"], un["negative_paired_law_VG"]
    )

    return {
        "positive_paired_action_necessary": {
            "safe_theta": safe_pos.tolist(),
            "unsafe_theta": unsafe_pos.tolist(),
            "safe_observables": sp,
            "unsafe_observables": up,
            "max_abs_proxy_rate_difference": float(np.max(np.abs(
                np.asarray(sp["proxy_rates_T_minus_plus"])
                - np.asarray(up["proxy_rates_T_minus_plus"])
            ))),
            "negative_paired_KL": categorical_kl(
                sp["negative_paired_law_VG"], up["negative_paired_law_VG"]
            ),
            "positive_paired_KL": dplus,
            "count_lower_bound_per_log_alpha_as_beta_to_zero": 1.0 / dplus,
            "cost_lower_bound_per_log_alpha_if_cost_2": 2.0 / dplus,
        },
        "negative_paired_action_necessary": {
            "safe_theta": safe_neg.tolist(),
            "unsafe_theta": unsafe_neg.tolist(),
            "safe_observables": sn,
            "unsafe_observables": un,
            "max_abs_proxy_rate_difference": float(np.max(np.abs(
                np.asarray(sn["proxy_rates_T_minus_plus"])
                - np.asarray(un["proxy_rates_T_minus_plus"])
            ))),
            "negative_paired_KL": dminus,
            "positive_paired_KL": categorical_kl(
                sn["positive_paired_law_VG"], un["positive_paired_law_VG"]
            ),
            "count_lower_bound_per_log_alpha_as_beta_to_zero": 1.0 / dminus,
            "cost_lower_bound_per_log_alpha_if_cost_2": 2.0 / dminus,
        },
        "scope": "Separate necessity over a parameter space containing pi_-=0 and pi_+=1; not pointwise necessity at every interior parameter.",
    }


def solve_candidate(seed=SEED, inner_starts=INNER_STARTS):
    bounds = [
        (Q0, 1.0 - EPS),
        (EPS, 1.0 - EPS),
        (EPS, 1.0 - EPS),
        (EPS, PI_MINUS_MAX),
        (PI_PLUS_MIN, 1.0 - EPS),
    ]
    channel_constraint = LinearConstraint(
        np.array([[0.0, 1.0, 1.0, 0.0, 0.0]]),
        -np.inf, 1.0 - EPS
    )

    def pure_minmax(x):
        return float(np.max(action_kl(x) / COSTS))

    de = differential_evolution(
        pure_minmax, bounds, constraints=(channel_constraint,),
        seed=seed, tol=1e-10, popsize=24, maxiter=2500,
        polish=False, workers=1
    )
    alt0 = de.x.copy()

    w0 = np.array([0.44, 0.10, 0.045, 0.267, 0.148])
    w0 /= w0.sum()
    t0 = float(pure_minmax(alt0))
    y0 = np.r_[alt0[1:], w0, t0]

    def equations(y):
        f, kappa, pi_m, pi_p = y[:4]
        w = y[4:9]
        t = y[9]
        alt = np.array([Q0, f, kappa, pi_m, pi_p])
        equalizer = action_kl(alt) / COSTS - t

        def weighted_kl(z):
            return float((w / COSTS) @ action_kl(np.r_[Q0, z]))
        nuisance_gradient = central_gradient(weighted_kl, y[:4])
        return np.r_[equalizer, nuisance_gradient, np.sum(w) - 1.0]

    fit = root(equations, y0, method="hybr", options={"xtol": 1e-11})
    if not fit.success and np.linalg.norm(equations(fit.x)) > 1e-7:
        raise RuntimeError(f"KKT solve failed: {fit.message}")

    f, kappa, pi_m, pi_p = fit.x[:4]
    w = fit.x[4:9]
    t = fit.x[9]
    alt = np.array([Q0, f, kappa, pi_m, pi_p])
    if np.any(w <= 0) or abs(w.sum() - 1.0) > 1e-7 or f + kappa > 1.0:
        raise RuntimeError("KKT candidate violates the interior constraints.")

    def weighted_objective(x):
        return float((w / COSTS) @ action_kl(x))

    rng = np.random.default_rng(seed)
    starts = [alt.copy()]
    for _ in range(inner_starts):
        f0 = rng.uniform(0.005, 0.30)
        k0 = rng.uniform(0.03, min(0.95, 1.0 - f0))
        starts.append(np.array([
            rng.uniform(Q0, 0.99), f0, k0,
            rng.uniform(0.0001, PI_MINUS_MAX),
            rng.uniform(PI_PLUS_MIN, 0.9999),
        ]))
    inner_values = []
    for start in starts:
        res = minimize(
            weighted_objective, start, method="SLSQP",
            bounds=bounds,
            constraints=[{"type": "ineq", "fun": lambda x: 1.0 - x[1] - x[2]}],
            options={"ftol": 1e-14, "maxiter": 2000},
        )
        if res.success:
            inner_values.append(float(res.fun))

    d = action_kl(alt)
    sample_shares = (w / COSTS) / np.sum(w / COSTS)
    avg_cost = float(sample_shares @ COSTS)
    hq = 1e-6

    def weighted_full(q):
        return float((w / COSTS) @ action_kl([q, f, kappa, pi_m, pi_p]))
    q_derivative = (weighted_full(Q0 + hq) - weighted_full(Q0)) / hq

    return {
        "true_theta": TRUE_THETA.tolist(),
        "q0": Q0,
        "purity_bounds": {"pi_minus": [0.0, PI_MINUS_MAX], "pi_plus": [PI_PLUS_MIN, 1.0]},
        "costs": COSTS.tolist(),
        "action_order": ["target_proxy", "negative_proxy", "positive_proxy", "negative_paired_VG", "positive_paired_VG"],
        "alternative_candidate_q_f_s_pi_minus_pi_plus": [Q0, f, f + kappa, pi_m, pi_p],
        "expenditure_shares": w.tolist(),
        "sample_count_shares": sample_shares.tolist(),
        "average_cost_per_acquired_observation": avg_cost,
        "action_KL": d.tolist(),
        "cost_normalized_action_KL": (d / COSTS).tolist(),
        "gamma_candidate": float(t),
        "gamma_upper_bound_from_feasible_alternative": float(t),
        "candidate_cost_coefficient_per_log_alpha": float(1.0 / t),
        "one_sided_q_boundary_derivative": float(q_derivative),
        "pure_minmax_differential_evolution_value": float(de.fun),
        "KKT_residual_norm": float(np.linalg.norm(equations(fit.x))),
        "inner_multistart": {
            "successful_starts_including_candidate": len(inner_values),
            "requested_starts_including_candidate": inner_starts + 1,
            "best_value": min(inner_values) if inner_values else None,
            "worst_value": max(inner_values) if inner_values else None,
            "range": (max(inner_values) - min(inner_values)) if inner_values else None,
        },
        "global_optimality_status": "NOT CERTIFIED. The alternative action-law family is nonconvex; differential evolution and multistart SLSQP are diagnostics, not a global lower-bound certificate. The feasible candidate establishes Gamma <= gamma_candidate.",
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", default="")
    parser.add_argument("--seed", type=int, default=SEED)
    parser.add_argument("--inner-starts", type=int, default=INNER_STARTS)
    args = parser.parse_args()

    result = {
        "status": "synthetic five-action global-game numerical saddle candidate; no BOF validation; no global optimality certificate",
        "model": solve_candidate(seed=args.seed, inner_starts=args.inner_starts),
        "endpoint_necessity": categorical_necessity(),
        "joint_sufficiency": {
            "sufficient_action_support": ["target_proxy", "negative_paired_VG", "positive_paired_VG"],
            "proof": [
                "The negative paired law identifies pi_minus from its V marginal and identifies f from G conditional on V=0, because 1-pi_minus >= 0.90.",
                "The positive paired law identifies pi_plus from its V marginal and identifies s from G conditional on V=1, because pi_plus >= 0.85.",
                "The target proxy law identifies p_T; with s>f, q=(p_T-f)/(s-f).",
                "Equality of these three action laws forces equality of all five latent parameters, including at pi_minus=0 and pi_plus=1.",
                "On a compact alternative parameter set and a fixed safe point q<q0, positive weights on these three actions give a strictly positive information rate.",
            ],
            "other_proxy_actions": "Negative and positive proxy-only arms are not needed for identification once their paired arms are observed; they may still improve the cost-information tradeoff.",
        },
    }
    output = json.dumps(result, indent=2)
    print(output)
    if args.output:
        path = Path(args.output)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(output + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
