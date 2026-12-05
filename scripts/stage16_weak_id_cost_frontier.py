#!/usr/bin/env python3
"""Stage 16 weak-identification cost frontier in a one-stratum imperfect-reference model.

Run:
    python scripts/stage16_weak_id_cost_frontier.py
    python scripts/stage16_weak_id_cost_frontier.py --output results/stage16_weak_id/summary.json

All results are synthetic. Requires numpy and scipy.
"""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import minimize


def kl(p, q):
    p = float(np.clip(p, 1e-14, 1 - 1e-14))
    q = float(np.clip(q, 1e-14, 1 - 1e-14))
    return p * math.log(p / q) + (1 - p) * math.log((1 - p) / (1 - q))


def local_design(q, f, s, costs):
    kappa = s - f
    h = f + kappa * q
    a = np.array([
        h * (1 - h),
        (1 - q) ** 2 * f * (1 - f),
        q ** 2 * s * (1 - s)
    ])
    c = np.asarray(costs, dtype=float)
    S = float(np.sqrt(a * c).sum())
    n_per_cost = np.sqrt(a / c) / S
    cost_shares = c * n_per_cost
    coefficient = 2 * S * S / (kappa * kappa)
    return {
        "kappa": kappa, "h": h, "A": a.tolist(), "S": S,
        "sample_counts_per_unit_cost": n_per_cost.tolist(),
        "cost_shares": cost_shares.tolist(),
        "cost_coefficient_per_log_alpha_over_delta_squared": coefficient
    }


def exact_profile_kl(delta, q, f, s, costs):
    design = local_design(q, f, s, costs)
    n = np.asarray(design["sample_counts_per_unit_cost"])
    kappa = s - f
    h = f + kappa * q
    q_alt = q + delta
    if q_alt >= 1:
        raise ValueError("q + delta must be below one")

    A = np.asarray(design["A"])
    D = float(np.sum(A / n))
    df0 = -kappa * delta * (1 - q) * f * (1 - f) / n[1] / D
    ds0 = -kappa * delta * q * s * (1 - s) / n[2] / D

    def objective(z):
        fp, sp = z
        hp = fp + (sp - fp) * q_alt
        if not (0 < fp < sp < 1 and 0 < hp < 1):
            return 1e6
        return (
            n[0] * kl(h, hp)
            + n[1] * kl(f, fp)
            + n[2] * kl(s, sp)
        )

    result = minimize(
        objective, np.array([f + df0, s + ds0]),
        method="SLSQP",
        bounds=[(1e-8, 1 - 1e-8), (1e-8, 1 - 1e-8)],
        constraints=[{"type": "ineq", "fun": lambda z: z[1] - z[0] - 1e-8}],
        options={"ftol": 1e-14, "maxiter": 2000}
    )
    if not result.success and result.fun > 0:
        raise RuntimeError(result.message)
    exact = float(result.fun)
    predicted = kappa * kappa * delta * delta / (2 * D)
    return {
        "delta": delta,
        "exact_profiled_KL_per_unit_cost": exact,
        "local_quadratic_KL_per_unit_cost": predicted,
        "exact_over_local": exact / predicted,
        "profiled_f_alt": float(result.x[0]),
        "profiled_s_alt": float(result.x[1]),
        "first_order_df": df0,
        "first_order_ds": ds0
    }


def weak_id_table(q=0.25, f=0.10, costs=(1.0, 2.0, 3.0)):
    rows = []
    for kappa in [0.8, 0.4, 0.2, 0.1]:
        rows.append(local_design(q, f, f + kappa, costs))
    return rows


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", default="")
    args = parser.parse_args()

    q, f, s = 0.25, 0.10, 0.90
    costs = (1.0, 2.0, 3.0)
    result = {
        "date": "2026-12-06",
        "status": "synthetic local weak-identification calculation; no BOF validation",
        "truth": {"q": q, "f": f, "s": s, "kappa": s - f,
                  "target_cost": costs[0], "negative_anchor_cost": costs[1],
                  "positive_anchor_cost": costs[2]},
        "optimal_local_design": local_design(q, f, s, costs),
        "exact_vs_local_profiled_KL": [
            exact_profile_kl(d, q, f, s, costs)
            for d in [0.1, 0.05, 0.02, 0.01, 0.005, 0.002]
        ],
        "weak_identification_scaling": weak_id_table(q, f, costs)
    }
    output = json.dumps(result, indent=2)
    print(output)
    if args.output:
        path = Path(args.output)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(output + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
