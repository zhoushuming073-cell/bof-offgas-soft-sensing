#!/usr/bin/env python3
"""Stage 19: bounded-purity anchor identification and local KL check.

Synthetic only. Requires numpy and scipy.
Run:
  python scripts/stage19_bounded_purity_identification.py
  python scripts/stage19_bounded_purity_identification.py --output results/stage19_bounded_purity/summary.json
"""
import argparse
import json
import numpy as np
from scipy.optimize import minimize


def bern_kl(p, q):
    p = np.clip(np.asarray(p, dtype=float), 1e-12, 1 - 1e-12)
    q = np.clip(np.asarray(q, dtype=float), 1e-12, 1 - 1e-12)
    return p * np.log(p / q) + (1 - p) * np.log((1 - p) / (1 - q))


def rates_from_latent(f, s, q, pi_minus, pi_plus):
    kappa = s - f
    return np.array([
        f + kappa * q,
        f + kappa * pi_minus,
        f + kappa * pi_plus,
    ])


def identify(p, pi_minus_max, pi_plus_min):
    p_t, p_m, p_p = map(float, p)
    d = p_p - p_m
    if d <= 0:
        raise ValueError("positive anchor rate must exceed negative anchor rate")
    r = (p_t - p_m) / d
    if not 0 <= r <= 1:
        raise ValueError("target proxy rate must be bracketed by anchor proxy rates")
    q_low = r * pi_plus_min
    q_high = (1 - r) * pi_minus_max + r
    return {"D": d, "R": r, "q_lower": q_low, "q_upper": q_high,
            "identified_width": q_high - q_low}


def reconstruct(p, r, pi_minus, pi_plus):
    p_t, p_m, p_p = map(float, p)
    d = p_p - p_m
    kappa = d / (pi_plus - pi_minus)
    f = p_m - kappa * pi_minus
    s = f + kappa
    q = (1 - r) * pi_minus + r * pi_plus
    fitted = rates_from_latent(f, s, q, pi_minus, pi_plus)
    return {"pi_minus": pi_minus, "pi_plus": pi_plus, "f": f,
            "s": s, "kappa": kappa, "q": q,
            "reconstructed_rates": fitted.tolist(),
            "max_abs_rate_error": float(np.max(np.abs(fitted - np.array(p))))}


def local_cost(p, pi_minus_max, q0, costs, budget):
    p = np.asarray(p, dtype=float)
    c = np.asarray(costs, dtype=float)
    info = identify(p, pi_minus_max, 0.0)
    d, r, q_u = info["D"], info["R"], info["q_upper"]
    delta = q0 - q_u
    if delta <= 0:
        return {"certifiable": False, "margin": delta}

    v = p * (1 - p)
    a = np.array([v[0], (1 - r) ** 2 * v[1], r ** 2 * v[2]])
    s_r = float(np.sqrt(a * c).sum())
    allocation = np.sqrt(a / c) / s_r
    n = budget * allocation
    r0 = (q0 - pi_minus_max) / (1 - pi_minus_max)
    delta_r = r0 - r

    # Exact finite-sample product KL projection onto the local boundary R(p') = r0.
    def r_fun(z):
        return (z[0] - z[1]) / (z[2] - z[1])

    fit = minimize(
        lambda z: float(np.sum(n * bern_kl(p, z))),
        x0=p + np.array([0.01, -0.01, -0.01]),
        method="SLSQP",
        bounds=[(1e-5, 1 - 1e-5)] * 3,
        constraints=[
            {"type": "eq", "fun": lambda z: r_fun(z) - r0},
            {"type": "ineq", "fun": lambda z: z[2] - z[1] - 1e-7},
        ],
        options={"ftol": 1e-12, "maxiter": 2000},
    )
    approx_kl = (d ** 2 * delta ** 2 * budget /
                 (2 * (1 - pi_minus_max) ** 2 * s_r ** 2))
    cost_coefficient = (2 * (1 - pi_minus_max) ** 2 * s_r ** 2 /
                        (d ** 2 * delta ** 2))
    return {
        "certifiable": True,
        "margin": delta,
        "R_null_boundary": r0,
        "delta_R": delta_r,
        "A": a.tolist(),
        "S_R": s_r,
        "allocation_per_cost_budget": allocation.tolist(),
        "cost_shares": (allocation * c).tolist(),
        "sample_counts_at_budget": n.tolist(),
        "actual_cost": float(n @ c),
        "local_cost_coefficient_per_log_alpha": cost_coefficient,
        "profile_kl_optimizer_success": bool(fit.success),
        "profile_kl_boundary_parameters": fit.x.tolist(),
        "profile_kl_exact": float(fit.fun),
        "profile_kl_quadratic": float(approx_kl),
        "profile_kl_exact_over_quadratic": float(fit.fun / approx_kl),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--output", default="")
    args = ap.parse_args()

    # True latent world and observable proxy rates.
    f, s, q = 0.10, 0.90, 0.30
    pi_m, pi_p = 0.05, 0.90
    p = rates_from_latent(f, s, q, pi_m, pi_p)
    pi_m_max, pi_p_min = 0.10, 0.85
    identified = identify(p, pi_m_max, pi_p_min)

    corners = [
        reconstruct(p, identified["R"], 0.0, pi_p_min),
        reconstruct(p, identified["R"], pi_m_max, 1.0),
        reconstruct(p, identified["R"], 0.0, 1.0),
        reconstruct(p, identified["R"], pi_m_max, pi_p_min),
    ]
    q0_crossing = 0.35
    q0_safe = 0.40
    result = {
        "status": "exact one-stratum partial-identification result; synthetic only",
        "true_latent_world": {"f": f, "s": s, "q": q,
                              "pi_minus": pi_m, "pi_plus": pi_p},
        "observed_proxy_rates": {"p_target": p[0], "p_negative": p[1],
                                 "p_positive": p[2]},
        "purity_bounds": {"pi_minus": [0.0, pi_m_max],
                          "pi_plus": [pi_p_min, 1.0]},
        "sharp_identified_set": identified,
        "endpoint_reconstructions": corners[:2],
        "all_corner_reconstructions": corners,
        "decision_regions": {
            "threshold_0_35": {
                "q0": q0_crossing,
                "identified_set_crosses_threshold":
                    identified["q_lower"] < q0_crossing <= identified["q_upper"],
                "proxy_only_uniform_certification": False,
                "reason": "same observable rates admit both a safe and an unsafe latent world"
            },
            "threshold_0_40": {
                "q0": q0_safe,
                "identified_set_entirely_safe": identified["q_upper"] < q0_safe,
                "proxy_only_population_certifiable": identified["q_upper"] < q0_safe
            }
        },
        "local_proxy_only_cost": local_cost(
            p, pi_m_max, q0_safe, [1.0, 2.0, 3.0], 10000.0
        )
    }
    output = json.dumps(result, indent=2)
    print(output)
    if args.output:
        from pathlib import Path
        path = Path(args.output)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(output + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
