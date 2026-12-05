#!/usr/bin/env python3
"""Global characteristic-cost solver for bounded-purity safety certification.

The false-safe observable set is represented by perspective variables
(f, kappa, z_T, z_minus, z_plus). For each radius t, intersection with the
product of inverse-Bernoulli-KL intervals is a linear-feasibility problem.

Requires numpy and scipy.
"""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, linprog
from scipy.special import expit, logit


def bernoulli_kl(p, q):
    p = float(p)
    q = float(q)
    if not 0.0 < p < 1.0:
        raise ValueError("The true Bernoulli means must be interior.")
    if not 0.0 < q < 1.0:
        return math.inf
    return (
        p * math.log(p / q)
        + (1.0 - p) * math.log((1.0 - p) / (1.0 - q))
    )


def kl_at_logit(p, y):
    log_q = -np.logaddexp(0.0, -y)
    log_1mq = -np.logaddexp(0.0, y)
    return (
        p * (math.log(p) - log_q)
        + (1.0 - p) * (math.log1p(-p) - log_1mq)
    )


def inverse_kl_interval(p, cost, radius):
    """Return [l,u] = {x: kl(p,x) <= cost*radius} stably."""
    p = float(p)
    cost = float(cost)
    radius = float(radius)
    if not 0.0 < p < 1.0 or cost <= 0.0 or radius < 0.0:
        raise ValueError("Require p in (0,1), positive cost and nonnegative radius.")
    if radius == 0.0:
        return p, p

    target = cost * radius
    y0 = float(logit(p))

    step = 1.0
    y_lo = y0 - step
    while kl_at_logit(p, y_lo) < target:
        step *= 2.0
        y_lo = y0 - step
    root_lo = brentq(
        lambda y: kl_at_logit(p, y) - target,
        y_lo, y0, xtol=1e-13
    )

    step = 1.0
    y_hi = y0 + step
    while kl_at_logit(p, y_hi) < target:
        step *= 2.0
        y_hi = y0 + step
    root_hi = brentq(
        lambda y: kl_at_logit(p, y) - target,
        y0, y_hi, xtol=1e-13
    )

    tiny = np.nextafter(0.0, 1.0)
    one_minus_eps = np.nextafter(1.0, 0.0)
    lower = float(np.clip(expit(root_lo), tiny, one_minus_eps))
    upper = float(np.clip(expit(root_hi), tiny, one_minus_eps))
    return lower, upper


def null_polytope_feasible(p, costs, q0, pi_minus_max, pi_plus_min,
                           radius, return_witness=False):
    """Check B0 intersect product_j {x: kl(p_j,x)<=cost_j*radius}.

    Variables are (f, kappa, z_T, z_minus, z_plus), with z_j=kappa*rho_j.
    """
    p = np.asarray(p, dtype=float)
    costs = np.asarray(costs, dtype=float)
    if p.shape != (3,) or costs.shape != (3,):
        raise ValueError("p and costs must each have length three.")
    if np.any((p <= 0.0) | (p >= 1.0)) or np.any(costs <= 0.0):
        raise ValueError("Require interior p and strictly positive costs.")
    if not 0.0 <= q0 <= 1.0:
        raise ValueError("q0 must lie in [0,1].")
    if not 0.0 <= pi_minus_max < pi_plus_min <= 1.0:
        raise ValueError("Require 0 <= pi_minus_max < pi_plus_min <= 1.")

    intervals = [
        inverse_kl_interval(p[j], costs[j], radius)
        for j in range(3)
    ]
    A = []
    b = []

    def add(row, rhs):
        A.append(row)
        b.append(rhs)

    # Channel closure: f >= 0, kappa >= 0, f+kappa <= 1.
    add([1, 1, 0, 0, 0], 1)

    # Unsafe latent prevalence q >= q0, and bracketing pi_- <= q <= pi_+.
    add([0, q0, -1, 0, 0], 0)
    add([0, -1, 1, 0, 0], 0)
    add([0, 0, -1, 1, 0], 0)
    add([0, 0, 1, 0, -1], 0)

    # Purity restrictions on the two anchor cohorts.
    add([0, -pi_minus_max, 0, 1, 0], 0)
    add([0, pi_plus_min, 0, 0, -1], 0)
    add([0, -1, 0, 0, 1], 0)

    # KL-box restrictions: lower_j <= f+z_j <= upper_j.
    for (lower, upper), index in zip(intervals, (2, 3, 4)):
        row = np.zeros(5)
        row[0], row[index] = -1.0, -1.0
        add(row, -lower)
        row = np.zeros(5)
        row[0], row[index] = 1.0, 1.0
        add(row, upper)

    result = linprog(
        np.zeros(5),
        A_ub=np.asarray(A, dtype=float),
        b_ub=np.asarray(b, dtype=float),
        bounds=[(0.0, 1.0)] * 5,
        method="highs",
        options={
            "primal_feasibility_tolerance": 1e-9,
            "dual_feasibility_tolerance": 1e-9,
        },
    )
    if not result.success:
        return (False, None, intervals) if return_witness else False

    if not return_witness:
        return True

    f, kappa, z_t, z_m, z_p = map(float, result.x)
    witness = {
        "f": max(0.0, f),
        "kappa": kappa,
        "s": max(0.0, f) + kappa,
        "p_star": [f + z_t, f + z_m, f + z_p],
    }
    if kappa > 1e-10:
        witness.update({
            "q": z_t / kappa,
            "pi_minus": z_m / kappa,
            "pi_plus": z_p / kappa,
        })
    return True, witness, intervals


def solve_global_rate(p, costs, q0, pi_minus_max, pi_plus_min, tol=1e-12):
    p = np.asarray(p, dtype=float)
    costs = np.asarray(costs, dtype=float)

    if null_polytope_feasible(
        p, costs, q0, pi_minus_max, pi_plus_min, 0.0
    ):
        return {
            "D_star": 0.0,
            "characteristic_cost": None,
            "identified_overlap": True,
            "least_favourable": None,
            "iterations": 0,
        }

    # A fixed feasible null configuration: f=.1, kappa=.5,
    # q=q0, pi_-=0, pi_+=1.
    p_null = np.array([0.1 + 0.5 * q0, 0.1, 0.6])
    high = max(
        bernoulli_kl(p[j], p_null[j]) / costs[j]
        for j in range(3)
    ) + 1e-12
    low = 0.0

    for iteration in range(1, 101):
        mid = 0.5 * (low + high)
        feasible = null_polytope_feasible(
            p, costs, q0, pi_minus_max, pi_plus_min, mid
        )
        if feasible:
            high = mid
        else:
            low = mid
        if high - low <= tol * max(1.0, high):
            break

    feasible, witness, intervals = null_polytope_feasible(
        p, costs, q0, pi_minus_max, pi_plus_min, high, return_witness=True
    )
    p_star = np.asarray(witness["p_star"], dtype=float)
    normalized_kl = [
        bernoulli_kl(p[j], p_star[j]) / costs[j]
        for j in range(3)
    ]
    return {
        "D_star": high,
        "characteristic_cost": 1.0 / high,
        "identified_overlap": False,
        "least_favourable": witness,
        "inverse_kl_intervals_at_D_star": intervals,
        "normalized_kl_at_witness": normalized_kl,
        "max_normalized_kl_at_witness": max(normalized_kl),
        "iterations": iteration,
    }


def simple_halfspace_benchmark(p, costs, q0, pi_minus_max, pi_plus_min):
    """Stage 21 outer-halfspace root and a direct null-feasibility check."""
    p = np.asarray(p, dtype=float)
    costs = np.asarray(costs, dtype=float)
    if not pi_minus_max < q0 < 1.0:
        return {"applicable": False}
    r0 = (q0 - pi_minus_max) / (1.0 - pi_minus_max)

    def intervals(radius):
        return [
            inverse_kl_interval(p[j], costs[j], radius)
            for j in range(3)
        ]

    def phi(radius):
        box = intervals(radius)
        return box[0][1] - (1.0 - r0) * box[1][0] - r0 * box[2][0]

    if phi(0.0) >= 0.0:
        radius = 0.0
        p_star = p.copy()
    else:
        high = 1e-8
        while phi(high) < 0.0:
            high *= 2.0
        radius = brentq(phi, 0.0, high, xtol=1e-13)
        box = intervals(radius)
        p_star = np.array([box[0][1], box[1][0], box[2][0]])

    in_null = null_polytope_feasible(
        p_star, np.ones(3), q0, pi_minus_max, pi_plus_min, 0.0
    )
    return {
        "applicable": True,
        "halfspace_rate": float(radius),
        "halfspace_cost": None if radius == 0.0 else float(1.0 / radius),
        "least_favourable_point": p_star.tolist(),
        "least_favourable_point_in_true_null_polytope": bool(in_null),
        "is_exact_global_rate": bool(in_null),
        "interpretation": (
            "Exact: the half-space minimizer belongs to the true bounded-purity null."
            if in_null else
            "Only an outer-halfspace lower bound on D*: the least-favourable point is infeasible."
        ),
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", default="")
    args = parser.parse_args()

    examples = {
        "stage21_simple_corner_benchmark": {
            "p": [0.34, 0.14, 0.82],
            "costs": [1.0, 2.0, 3.0],
            "q0": 0.40,
            "pi_minus_max": 0.10,
            "pi_plus_min": 0.85,
        },
        "counterexample_A_halfspace_rate_zero_but_global_positive": {
            "p": [0.20, 0.01, 0.90],
            "costs": [1.0, 1.0, 1.0],
            "q0": 0.25,
            "pi_minus_max": 0.10,
            "pi_plus_min": 0.90,
        },
        "counterexample_B_halfspace_root_not_feasible": {
            "p": [0.20, 0.10, 0.99],
            "costs": [1.0, 1.0, 1.0],
            "q0": 0.25,
            "pi_minus_max": 0.10,
            "pi_plus_min": 0.90,
        },
    }
    results = {
        "status": (
            "exact global characteristic-rate computation by inverse-KL/LP bisection; "
            "synthetic only; no BOF validation or new general sequential theorem"
        ),
        "examples": {},
    }
    for name, spec in examples.items():
        p = spec["p"]
        costs = spec["costs"]
        q0 = spec["q0"]
        bar = spec["pi_minus_max"]
        under = spec["pi_plus_min"]
        results["examples"][name] = {
            "input": spec,
            "global_game": solve_global_rate(p, costs, q0, bar, under),
            "stage21_halfspace_benchmark": simple_halfspace_benchmark(
                p, costs, q0, bar, under
            ),
        }

    output = json.dumps(results, indent=2)
    print(output)
    if args.output:
        path = Path(args.output)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(output + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
