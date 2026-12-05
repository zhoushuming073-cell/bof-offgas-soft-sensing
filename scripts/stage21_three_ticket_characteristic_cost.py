#!/usr/bin/env python3
"""Stage 21 exact inverse-KL information game for the bounded-purity simple-corner regime.

Run:
  python scripts/stage21_three_ticket_characteristic_cost.py
  python scripts/stage21_three_ticket_characteristic_cost.py --output results/stage21_three_ticket_game/summary.json

Requires numpy and scipy. Synthetic benchmark only.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import brentq


def kl(p, q):
    p = float(np.clip(p, 1e-14, 1 - 1e-14))
    q = float(np.clip(q, 1e-14, 1 - 1e-14))
    return p * np.log(p / q) + (1 - p) * np.log((1 - p) / (1 - q))


def upper_kl_endpoint(p, cost, t):
    if t == 0:
        return p
    return brentq(lambda q: kl(p, q) - cost * t, p, 1 - 1e-14)


def lower_kl_endpoint(p, cost, t):
    if t == 0:
        return p
    return brentq(lambda q: kl(p, q) - cost * t, 1e-14, p)


def solve_game(p, costs, pi_minus_max, q0):
    p = np.asarray(p, dtype=float)
    costs = np.asarray(costs, dtype=float)
    p_t, p_m, p_p = p
    c_t, c_m, c_p = costs
    D = p_p - p_m
    if D <= 0:
        raise ValueError("Need p_plus > p_minus.")
    R = (p_t - p_m) / D
    if not 0 <= R < 1:
        raise ValueError("Need a strictly bracketed safe point.")
    q_u = pi_minus_max + (1 - pi_minus_max) * R
    if not q_u < q0 < 1:
        raise ValueError("Need q_U < q0 < 1.")
    r0 = (q0 - pi_minus_max) / (1 - pi_minus_max)
    if not 0 < r0 < 1:
        raise ValueError("Need r0 in (0, 1).")

    a = np.array([1.0, -(1 - r0), -r0])

    def phi(t):
        ut = upper_kl_endpoint(p_t, c_t, t)
        lm = lower_kl_endpoint(p_m, c_m, t)
        lp = lower_kl_endpoint(p_p, c_p, t)
        return ut - (1 - r0) * lm - r0 * lp

    hi = 1e-8
    while phi(hi) < 0:
        hi *= 2
        if hi > 100:
            raise RuntimeError("Failed to bracket the inverse-KL root.")
    t_star = brentq(phi, 0.0, hi, xtol=1e-14, rtol=1e-13)

    p_star = np.array([
        upper_kl_endpoint(p_t, c_t, t_star),
        lower_kl_endpoint(p_m, c_m, t_star),
        lower_kl_endpoint(p_p, c_p, t_star),
    ])
    dprime = (p_star - p) / (p_star * (1 - p_star))
    w_unnorm = costs * a / dprime
    w = w_unnorm / w_unnorm.sum()
    count_rates = w / costs
    count_shares = count_rates / count_rates.sum()

    A = p * (1 - p)
    S_r0 = (
        np.sqrt(c_t * A[0])
        + (1 - r0) * np.sqrt(c_m * A[1])
        + r0 * np.sqrt(c_p * A[2])
    )
    S_R = (
        np.sqrt(c_t * A[0])
        + (1 - R) * np.sqrt(c_m * A[1])
        + R * np.sqrt(c_p * A[2])
    )
    delta = q0 - q_u
    g = float(a @ p)
    d_quad_r0 = g * g / (2 * S_r0 * S_r0)
    cost_quad_r0 = 1 / d_quad_r0
    cost_quad_R = (
        2 * (1 - pi_minus_max) ** 2 * S_R ** 2 / (D ** 2 * delta ** 2)
    )
    exact_kl = np.array([kl(p[j], p_star[j]) for j in range(3)])
    p_t_star, p_m_star, p_p_star = map(float, p_star)
    d_star = p_p_star - p_m_star
    bracketed_lf = bool(
        d_star > 0 and p_m_star <= p_t_star <= p_p_star
    )
    # At the half-space boundary R*=r0, the rectangle upper corner
    # (pi_-,pi_+)=(pi_minus_max,1) is feasible iff these weak inequalities hold.
    corner_feasible_lf = bool(
        bracketed_lf
        and d_star <= 1 - pi_minus_max + 1e-9
        and p_m_star >= pi_minus_max * p_p_star - 1e-9
    )
    if corner_feasible_lf:
        kappa_lf = d_star / (1 - pi_minus_max)
        f_lf = p_m_star - kappa_lf * pi_minus_max
        q_lf = (p_t_star - f_lf) / kappa_lf
        lf_corner_witness = {
            "q": float(q_lf),
            "pi_minus": float(pi_minus_max),
            "pi_plus": 1.0,
            "f": float(f_lf),
            "s": float(p_p_star),
            "kappa": float(kappa_lf),
        }
    else:
        lf_corner_witness = None

    return {
        "D": D,
        "R": R,
        "q_upper_rectangle_outer_bound": q_u,
        "q0": q0,
        "margin_from_outer_bound": delta,
        "r0": r0,
        "false_safe_halfspace_coefficients": a.tolist(),
        "simple_halfspace_rate": t_star,
        "simple_halfspace_cost_coefficient": 1 / t_star,
        "least_favourable_alternative": p_star.tolist(),
        "least_favourable_boundary_residual": float(a @ p_star),
        "least_favourable_bracketed": bracketed_lf,
        "upper_corner_feasible_at_least_favourable_point": corner_feasible_lf,
        "least_favourable_null_witness": lf_corner_witness,
        "simple_root_is_exact_global_rate": corner_feasible_lf,
        "global_rate_interpretation": (
            "Exact global characteristic rate: the half-space minimizer is feasible "
            "under the bounded-purity null."
            if corner_feasible_lf else
            "Only a lower bound from an outer half-space: the least-favourable point "
            "does not belong to the bounded-purity null. Use the global polytope solver."
        ),
        "kl_by_stream": exact_kl.tolist(),
        "kl_per_cost_by_stream": (exact_kl / costs).tolist(),
        "optimal_cost_fractions_w_for_halfspace": w.tolist(),
        "sample_count_fractions_for_halfspace": count_shares.tolist(),
        "local_quadratic_cost_using_r0": cost_quad_r0,
        "local_quadratic_cost_using_R": cost_quad_R,
        "relative_gap_local_r0": float(cost_quad_r0 / (1 / t_star) - 1),
        "relative_gap_stage19_R": float(cost_quad_R / (1 / t_star) - 1),
        "all_three_constraints_active": bool(
            np.max(np.abs(exact_kl / costs - t_star)) < 1e-8
        ),
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--output", default="")
    args = ap.parse_args()
    result = {
        "status": "exact model-specific information-game root; synthetic only",
        "reference": "Skiredj et al. (2026), characteristic-cost framework",
        "example": solve_game(
            p=[0.34, 0.14, 0.82],
            costs=[1.0, 2.0, 3.0],
            pi_minus_max=0.10,
            q0=0.40,
        ),
    }
    output = json.dumps(result, indent=2)
    print(output)
    if args.output:
        path = Path(args.output)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(output + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
