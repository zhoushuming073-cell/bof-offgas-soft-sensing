#!/usr/bin/env python3
"""Stage 14 continuous composite-null primal/dual verification.

Run from repository root:
    python scripts/stage14_continuous_duality.py
    python scripts/stage14_continuous_duality.py --output results/stage14_continuous_duality/summary.json

All examples are synthetic. Requires numpy and scipy.
"""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, linprog


def kl(p, q):
    p = float(np.clip(p, 1e-14, 1 - 1e-14))
    q = float(np.clip(q, 1e-14, 1 - 1e-14))
    return p * math.log(p / q) + (1 - p) * math.log((1 - p) / (1 - q))


def h_true(x):
    return 0.2 + 0.2 * x


def b_target(x):
    h = h_true(x)
    delta = 0.04 + 0.04 * x
    return kl(h, h + 0.2 * delta)


def c_gold(x):
    return 0.2 + 0.1 * x


def continuous_solution():
    c0 = 0.05
    t0 = 0.2
    d_minus = kl(0.1, 0.1 - 0.08 * t0)
    d_plus = kl(0.9, 0.9 - 0.08 * t0)

    def dual_slack_at_threshold(x0):
        mu_c = c_gold(x0) / b_target(x0)
        value = quad(
            lambda x: max(mu_c * b_target(x) - c_gold(x), 0.0),
            0.0, 1.0, epsabs=1e-12
        )[0]
        return value - c0

    x_star = brentq(dual_slack_at_threshold, 0.0, 1.0, xtol=1e-13)
    mu_c = c_gold(x_star) / b_target(x_star)
    info_integral = quad(b_target, x_star, 1.0, epsabs=1e-13)[0]
    cost_integral = quad(c_gold, x_star, 1.0, epsabs=1e-13)[0]
    x_rate = 1.0 / info_integral
    v_cost = x_rate * cost_integral
    x_cost = 0.05 * x_rate
    z_minus = 1.0 / d_minus
    z_plus = 1.0 / d_plus
    total = x_cost + v_cost + z_minus + z_plus

    return {
        "true_violation_rate": 0.25,
        "safety_threshold": 0.252,
        "false_branch_violation_rates_at_t_min": {
            "A_negative_anchor": 0.2647058823529411,
            "B_positive_anchor": 0.25510204081632654,
            "C_target_verification": 0.265
        },
        "t_interval": [0.2, 1.0],
        "costs": {"cheap": 0.05, "target_gold": "0.2 + 0.1*x",
                  "negative_anchor": 1.0, "positive_anchor": 1.0},
        "threshold_x_star": x_star,
        "target_audit_density": x_rate,
        "target_audit_probability": "1{x >= x_star}",
        "negative_anchor_rate": z_minus,
        "positive_anchor_rate": z_plus,
        "dual_measure_masses": {
            "A_negative_anchor": z_minus,
            "B_positive_anchor": z_plus,
            "C_target_verification": mu_c
        },
        "dual_total_mass": z_minus + z_plus + mu_c,
        "cost_breakdown": {
            "cheap_target": x_cost,
            "target_verification": v_cost,
            "negative_anchor": z_minus,
            "positive_anchor": z_plus
        },
        "primal_total_cost": total,
        "dual_total_value": z_minus + z_plus + mu_c,
        "target_information_integral": x_rate * info_integral,
        "negative_anchor_information": z_minus * d_minus,
        "positive_anchor_information": z_plus * d_plus,
        "positive_part_dual_budget": quad(
            lambda x: max(mu_c * b_target(x) - c_gold(x), 0.0),
            0.0, 1.0, epsabs=1e-12
        )[0],
        "negative_anchor_kl": d_minus,
        "positive_anchor_kl": d_plus
    }


def discretized_lp(n_bins):
    x = (np.arange(n_bins) + 0.5) / n_bins
    p = np.full(n_bins, 1.0 / n_bins)
    b = np.array([b_target(v) for v in x])
    cg = np.array([c_gold(v) for v in x])
    dm = kl(0.1, 0.1 - 0.08 * 0.2)
    dp = kl(0.9, 0.9 - 0.08 * 0.2)

    # Primal variables: cheap count x0, audit density v_1..v_K, z-, z+.
    c_primal = np.r_[0.05, p * cg, 1.0, 1.0]
    A_primal = np.zeros((n_bins + 3, n_bins + 3))
    rhs_primal = np.r_[-np.ones(3), np.zeros(n_bins)]
    A_primal[0, -2] = -dm
    A_primal[1, -1] = -dp
    A_primal[2, 1:1 + n_bins] = -p * b
    for j in range(n_bins):
        A_primal[3 + j, 0] = -1.0
        A_primal[3 + j, 1 + j] = 1.0

    primal = linprog(
        c_primal, A_ub=A_primal, b_ub=rhs_primal,
        bounds=[(0, None)] * (n_bins + 3), method="highs"
    )
    if not primal.success:
        raise RuntimeError(primal.message)

    # Dual variables: three least-favourable alternatives and lambda_j >= 0.
    c_dual = np.r_[-np.ones(3), np.zeros(n_bins)]
    A_dual = np.zeros((n_bins + 3, n_bins + 3))
    rhs_dual = np.r_[0.05, cg, 1.0, 1.0]
    A_dual[0, 3:] = p
    for j in range(n_bins):
        A_dual[1 + j, 2] = b[j]
        A_dual[1 + j, 3 + j] = -1.0
    A_dual[n_bins + 1, 0] = dm
    A_dual[n_bins + 2, 1] = dp

    dual = linprog(
        c_dual, A_ub=A_dual, b_ub=rhs_dual,
        bounds=[(0, None)] * (n_bins + 3), method="highs"
    )
    if not dual.success:
        raise RuntimeError(dual.message)

    cheap = primal.x[0]
    v = primal.x[1:1 + n_bins]
    audit = v / cheap if cheap > 0 else np.zeros(n_bins)
    return {
        "bins": n_bins,
        "primal_value": float(primal.fun),
        "dual_value": float(-dual.fun),
        "absolute_duality_gap": float(abs(primal.fun + dual.fun)),
        "cheap_rate": float(cheap),
        "negative_anchor_rate": float(primal.x[-2]),
        "positive_anchor_rate": float(primal.x[-1]),
        "audited_bin_fraction": float(np.mean(audit > 0.5)),
        "first_audited_midpoint": float(x[np.where(audit > 0.5)[0][0]])
            if np.any(audit > 0.5) else None
    }


def pilot_scaling():
    rows = []
    for L in [1e3, 1e4, 1e5, 1e6]:
        m = L ** (2.0 / 3.0)
        delta = L ** (-1.0 / 8.0)
        pilot_error = m ** -0.5
        rows.append({
            "log_alpha_inverse_L": L,
            "pilot_size_m": m,
            "pilot_cost_fraction_m_over_L": m / L,
            "root_m_error_scale": pilot_error,
            "slack_delta": delta,
            "slack_over_pilot_error": delta / pilot_error,
            "slack_margin_over_sqrt_L_log_L":
                delta * L / math.sqrt(L * math.log(L))
        })
    return rows


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", default="")
    args = parser.parse_args()

    result = {
        "date": "2026-12-06",
        "status": "synthetic continuous-covariate primal-dual check; no BOF validation",
        "continuous_exact_solution": continuous_solution(),
        "discretized_primal_dual": [
            discretized_lp(n) for n in [20, 40, 80, 160, 320, 640]
        ],
        "pilot_asymptotic_scaling": pilot_scaling()
    }
    output = json.dumps(result, indent=2)
    print(output)
    if args.output:
        path = Path(args.output)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(output + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
