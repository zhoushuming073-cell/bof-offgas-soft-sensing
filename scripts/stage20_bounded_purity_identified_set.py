#!/usr/bin/env python3
"""Exact sharp identified set for a bounded-purity, shared misclassification channel.

Run:
    python scripts/stage20_bounded_purity_identified_set.py
    python scripts/stage20_bounded_purity_identified_set.py --output results/stage20_bounded_purity/summary.json

Requires numpy and scipy. Inputs are population rates; no sampling uncertainty is included.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import linprog


def identified_interval(p_target, p_minus, p_plus, pi_minus_max, pi_plus_min):
    vals = np.asarray([p_target, p_minus, p_plus, pi_minus_max, pi_plus_min], float)
    if np.any((vals < 0) | (vals > 1)):
        raise ValueError("All probabilities and purity bounds must lie in [0, 1].")
    if not pi_minus_max < pi_plus_min:
        raise ValueError("Purity intervals must be separated: pi_minus_max < pi_plus_min.")
    d = p_plus - p_minus
    if d <= 0:
        raise ValueError("Need p_plus > p_minus.")
    r = (p_target - p_minus) / d
    if not 0 <= r <= 1:
        raise ValueError("Target rate is not bracketed by the two anchor rates.")

    # x = (pi_minus, pi_plus). Feasibility of 0<=f<s<=1:
    # pi_plus-pi_minus >= d
    # p_minus(pi_plus-pi_minus)-d*pi_minus >= 0
    # (1-p_minus)(pi_plus-pi_minus)-d(1-pi_minus) >= 0
    A = np.array([
        [1.0, -1.0],
        [p_minus + d, -p_minus],
        [1.0 - p_minus - d, -(1.0 - p_minus)],
    ])
    b = np.array([-d, 0.0, -d])
    bounds = [(0.0, pi_minus_max), (pi_plus_min, 1.0)]
    objective = np.array([1.0 - r, r])

    lo = linprog(objective, A_ub=A, b_ub=b, bounds=bounds, method="highs")
    hi = linprog(-objective, A_ub=A, b_ub=b, bounds=bounds, method="highs")
    if not lo.success or not hi.success:
        return {
            "feasible_closure": False,
            "strict_model_feasible": False,
            "message": "No latent parameter tuple satisfies the observed rates, purity bounds and probability constraints.",
            "D": d,
            "R": r,
            "A_ub": A.tolist(),
            "b_ub": b.tolist(),
        }

    # Strict 0 < f < s < 1 is equivalent to strict positivity of all
    # three slacks: y-x-D, p_minus*(y-x)-D*x, and
    # (1-p_minus)*(y-x)-D*(1-x). Maximize their common minimum.
    A_strict = np.column_stack([A, np.ones(3)])
    strict = linprog(
        np.array([0.0, 0.0, -1.0]),
        A_ub=A_strict,
        b_ub=b,
        bounds=bounds + [(0.0, None)],
        method="highs",
    )
    strict_margin = float(strict.x[2]) if strict.success else 0.0

    def reconstruct(x):
        pi_m, pi_p = map(float, x)
        gap = pi_p - pi_m
        kappa = d / gap
        f = p_minus - kappa * pi_m
        s = f + kappa
        q = (1.0 - r) * pi_m + r * pi_p
        return {
            "pi_minus": pi_m,
            "pi_plus": pi_p,
            "kappa": kappa,
            "f": f,
            "s": s,
            "q": q,
            "reconstructed_rates": {
                "p_minus": f + kappa * pi_m,
                "p_plus": f + kappa * pi_p,
                "p_target": f + kappa * q,
            },
        }

    rect_lo = r * pi_plus_min
    rect_hi = (1.0 - r) * pi_minus_max + r
    return {
        "feasible_closure": True,
        "strict_model_feasible": bool(strict.success and strict_margin > 1e-10),
        "strict_feasibility_margin": strict_margin,
        "strict_model_note": "The closure LP gives sharp infimum/supremum only when a strict-interior feasible point exists; otherwise the strict model is empty.",
        "D": d,
        "R": r,
        "sharp_closure": {
            "q_lower": float(lo.fun),
            "q_upper": float(-hi.fun),
            "lower_witness": reconstruct(lo.x),
            "upper_witness": reconstruct(hi.x),
        },
        "rectangle_outer_bound": {
            "q_lower": rect_lo,
            "q_upper": rect_hi,
            "lower_corner_feasible": bool(np.all(A @ np.array([0.0, pi_plus_min]) <= b + 1e-9)),
            "upper_corner_feasible": bool(np.all(A @ np.array([pi_minus_max, 1.0]) <= b + 1e-9)),
        },
        "identified_width": float(-hi.fun - lo.fun),
        "rectangle_width": float(rect_hi - rect_lo),
        "overstatement_upper": float(rect_hi + hi.fun),
        "feasibility_constraints": {"A_ub": A.tolist(), "b_ub": b.tolist()},
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", default="")
    args = parser.parse_args()
    examples = {
        "upper_corner_infeasible": {
            "p_target": 0.20, "p_minus": 0.01, "p_plus": 0.90,
            "pi_minus_max": 0.10, "pi_plus_min": 0.90,
        },
        "lower_corner_infeasible": {
            "p_target": 0.20, "p_minus": 0.10, "p_plus": 0.99,
            "pi_minus_max": 0.10, "pi_plus_min": 0.90,
        },
    }
    results = {
        "status": "exact population identification; no BOF validation or finite-sample inference",
        "examples": {
            name: identified_interval(**args_)
            for name, args_ in examples.items()
        },
    }
    output = json.dumps(results, indent=2)
    print(output)
    if args.output:
        path = Path(args.output)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(output + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
