#!/usr/bin/env python3
"""Interval branch-and-bound lower bound for the Stage 22 fixed-design game.

The relaxation bounds each Bernoulli KL term over interval enclosures of its
alternative probability. The lower bound is valid in real arithmetic; this
floating-point implementation is not a formally verified directed-rounding
certificate. Requires numpy and scipy.
"""
import argparse
import heapq
import json
import math
import time
from pathlib import Path

import numpy as np
from scipy.optimize import minimize


TRUE = np.array([0.30, 0.10, 0.90, 0.05, 0.90])
Q0 = 0.35
BAR = 0.10
UNDER = 0.85
COSTS = np.array([0.30, 0.20, 0.20, 2.0, 2.0])
W = np.array([
    0.44452274552761745,
    0.08170733982672881,
    0.055614721504775824,
    0.2555150918512437,
    0.16264010128963413,
])
COEF = W / COSTS
K_TRUE = TRUE[2] - TRUE[1]
P_TRUE = np.array([
    TRUE[1] + K_TRUE * TRUE[0],
    TRUE[1] + K_TRUE * TRUE[3],
    TRUE[1] + K_TRUE * TRUE[4],
])


def kl(p, x):
    if x <= 0.0 or x >= 1.0:
        return math.inf
    return p * math.log(p / x) + (1.0 - p) * math.log((1.0 - p) / (1.0 - x))


def objective(x):
    q, f, k, pm, pp = map(float, x)
    s = f + k
    p_alt = [f + k * q, f + k * pm, f + k * pp]
    d = np.array([
        kl(P_TRUE[0], p_alt[0]),
        kl(P_TRUE[1], p_alt[1]),
        kl(P_TRUE[2], p_alt[2]),
        kl(TRUE[3], pm) + TRUE[3] * kl(TRUE[2], s) + (1.0 - TRUE[3]) * kl(TRUE[1], f),
        kl(TRUE[4], pp) + TRUE[4] * kl(TRUE[2], s) + (1.0 - TRUE[4]) * kl(TRUE[1], f),
    ])
    return float(COEF @ d)


def min_kl_interval(p, lo, hi):
    lo = max(0.0, float(lo))
    hi = min(1.0, float(hi))
    if hi < p:
        return kl(p, hi)
    if lo > p:
        return kl(p, lo)
    return 0.0


def lower_bound(box):
    (ql, qh), (fl, fh), (kl_, kh), (ml, mh), (pl, ph) = box
    if fl + kl_ > 1.0:
        return math.inf
    pTl, pTh = fl + kl_ * ql, min(1.0, fh + kh * qh)
    pMl, pMh = fl + kl_ * ml, min(1.0, fh + kh * mh)
    pPl, pPh = fl + kl_ * pl, min(1.0, fh + kh * ph)
    sl, sh = fl + kl_, min(1.0, fh + kh)
    value = 0.0
    value += COEF[0] * min_kl_interval(P_TRUE[0], pTl, pTh)
    value += COEF[1] * min_kl_interval(P_TRUE[1], pMl, pMh)
    value += COEF[2] * min_kl_interval(P_TRUE[2], pPl, pPh)
    value += COEF[3] * (
        min_kl_interval(TRUE[3], ml, mh)
        + TRUE[3] * min_kl_interval(TRUE[2], sl, sh)
        + (1.0 - TRUE[3]) * min_kl_interval(TRUE[1], fl, fh)
    )
    value += COEF[4] * (
        min_kl_interval(TRUE[4], pl, ph)
        + TRUE[4] * min_kl_interval(TRUE[2], sl, sh)
        + (1.0 - TRUE[4]) * min_kl_interval(TRUE[1], fl, fh)
    )
    return value


def feasible_midpoint(box):
    x = np.array([(a + b) / 2.0 for a, b in box])
    if x[1] + x[2] > 1.0:
        x[2] = max(0.0, 1.0 - x[1])
    return x


def solve(max_nodes=500_000, tolerance=2e-7):
    x0 = np.array([
        0.35, 0.0789646312384156, 0.7961965010201493,
        0.06379355884845686, 0.9159285049006226,
    ])
    constraints = [{"type": "ineq", "fun": lambda x: 1.0 - x[1] - x[2]}]
    bounds = [(Q0, 1.0), (0.0, 1.0), (0.0, 1.0), (0.0, BAR), (UNDER, 1.0)]
    fit = minimize(
        objective, x0, method="SLSQP", bounds=bounds, constraints=constraints,
        options={"ftol": 1e-14, "maxiter": 2000}
    )
    best = float(fit.fun)
    best_x = fit.x.copy()

    initial = ((Q0, 1.0), (0.0, 1.0), (0.0, 1.0), (0.0, BAR), (UNDER, 1.0))
    heap = []
    serial = 0
    heapq.heappush(heap, (lower_bound(initial), serial, initial))
    serial += 1
    nodes = 0
    scales = np.array([1.0 - Q0, 1.0, 1.0, BAR, 1.0 - UNDER])
    start = time.time()

    while heap and nodes < max_nodes:
        global_lb = heap[0][0]
        if best - global_lb <= tolerance:
            break
        lb, _, box = heapq.heappop(heap)
        if lb >= best - tolerance:
            continue
        nodes += 1
        xm = feasible_midpoint(box)
        val = objective(xm)
        if val < best:
            best, best_x = val, xm.copy()
        widths = np.array([b - a for a, b in box])
        dim = int(np.argmax(widths / scales))
        a, b = box[dim]
        m = 0.5 * (a + b)
        for lo, hi in ((a, m), (m, b)):
            child = list(box)
            child[dim] = (lo, hi)
            child = tuple(child)
            child_lb = lower_bound(child)
            if child_lb < best - tolerance:
                heapq.heappush(heap, (child_lb, serial, child))
                serial += 1

    lb = float(heap[0][0] if heap else best)
    # Numerical safety subtraction; not a directed-rounding proof.
    lb_safe = max(0.0, lb - 1e-10)
    gamma_upper = 0.00227293613116541
    return {
        "fixed_design_expenditure_shares": W.tolist(),
        "fixed_design_inner_feasible_upper": best,
        "interval_relaxation_lower_bound": lb_safe,
        "nodes_expanded": nodes,
        "remaining_boxes": len(heap),
        "tolerance": tolerance,
        "max_nodes": max_nodes,
        "elapsed_seconds": time.time() - start,
        "feasible_witness_q_f_kappa_pi_minus_pi_plus": best_x.tolist(),
        "gamma_lower_bound_from_fixed_design": lb_safe,
        "gamma_upper_bound_from_feasible_unsafe_alternative": gamma_upper,
        "gamma_interval": [lb_safe, gamma_upper],
        "characteristic_cost_interval": [1.0 / gamma_upper, 1.0 / lb_safe],
        "status": (
            "preliminary interval branch-and-bound bound; real-arithmetic enclosure "
            "logic, but floating-point implementation is not formally verified with directed rounding"
        ),
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--max-nodes", type=int, default=500_000)
    parser.add_argument("--tolerance", type=float, default=2e-7)
    parser.add_argument("--output", default="")
    args = parser.parse_args()
    result = solve(args.max_nodes, args.tolerance)
    output = json.dumps(result, indent=2)
    print(output)
    if args.output:
        path = Path(args.output)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(output + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
