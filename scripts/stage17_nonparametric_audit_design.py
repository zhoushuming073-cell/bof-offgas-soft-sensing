#!/usr/bin/env python3
"""Stage 17 nonparametric continuous-covariate audit propensity.

Run:
    python scripts/stage17_nonparametric_audit_design.py
    python scripts/stage17_nonparametric_audit_design.py --output results/stage17_nonparametric_audit/summary.json

All data are synthetic. Requires numpy and scipy.
"""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, minimize


def h(x):
    return 0.2 + 0.2 * x


def w(x):
    z = h(x)
    return z * (1 - z)


def c_gold(x):
    return 1.0 + 10.0 * x


def solve_continuous(c0=0.05):
    def propensity(x, tau):
        return min(1.0, tau * math.sqrt(w(x) / c_gold(x)))

    def moments(tau):
        C = c0 + quad(lambda x: c_gold(x) * propensity(x, tau),
                      0.0, 1.0, epsabs=1e-12)[0]
        V = quad(lambda x: w(x) / propensity(x, tau),
                 0.0, 1.0, epsabs=1e-12)[0]
        return C, V

    def equation(tau):
        C, V = moments(tau)
        return tau * tau - C / V

    hi = 1.0
    while equation(hi) < 0:
        hi *= 2.0
    tau = brentq(equation, 1e-8, hi, xtol=1e-13)
    C, V = moments(tau)

    q, f, s = 0.25, 0.10, 0.90
    kappa = s - f
    A_minus = (1 - q) ** 2 * f * (1 - f)
    A_plus = q ** 2 * s * (1 - s)
    c_minus, c_plus = 2.0, 3.0
    S_target = math.sqrt(C * V)
    S_total = S_target + math.sqrt(A_minus * c_minus) + math.sqrt(A_plus * c_plus)
    A = [V, A_minus, A_plus]
    costs = [C, c_minus, c_plus]
    counts_per_cost = [math.sqrt(A[j] / costs[j]) / S_total for j in range(3)]
    cost_shares = [costs[j] * counts_per_cost[j] for j in range(3)]

    grid = np.linspace(0, 1, 6)
    rvals = [propensity(float(x), tau)]
    rvals = [propensity(float(x), tau) for x in grid]

    blind_mass = 0.2
    risk_increment = 0.02
    eta_max_before = 0.125 + 0.25
    eta_max_after = eta_max_before + risk_increment / blind_mass

    return {
        "truth": {"q": q, "f": f, "s": s, "kappa": kappa,
                  "eta": "0.125 + 0.25*x", "h": "0.2 + 0.2*x"},
        "costs": {"cheap_target": c0, "reference": "1 + 10*x",
                  "negative_anchor": c_minus, "positive_anchor": c_plus},
        "optimal_scalar_tau": tau,
        "propensity_grid_x_0_0_2_0_4_0_6_0_8_1": rvals,
        "minimum_propensity": min(rvals),
        "target_cost_per_target_unit": C,
        "effective_target_variance_factor": V,
        "target_sqrt_cost_information": S_target,
        "negative_anchor_variance_factor": A_minus,
        "positive_anchor_variance_factor": A_plus,
        "total_S": S_total,
        "local_cost_coefficient_per_log_alpha_over_delta_squared":
            2 * S_total * S_total / (kappa * kappa),
        "sample_counts_per_unit_total_cost": counts_per_cost,
        "cost_shares": cost_shares,
        "blind_region_counterexample": {
            "blind_region": "[0.8,1]",
            "blind_mass": blind_mass,
            "risk_increment": risk_increment,
            "eta_max_before": eta_max_before,
            "eta_max_after": eta_max_after,
            "q_before": q,
            "q_after": q + risk_increment,
            "observed_law_difference": 0.0
        }
    }


def discretized(n_bins, c0=0.05):
    x = (np.arange(n_bins) + 0.5) / n_bins
    ww = np.array([w(float(z)) for z in x])
    cc = np.array([c_gold(float(z)) for z in x])

    def r_of_tau(tau):
        return np.minimum(1.0, tau * np.sqrt(ww / cc))

    def moments(tau):
        r = r_of_tau(tau)
        C = c0 + float(np.mean(cc * r))
        V = float(np.mean(ww / r))
        return C, V, r

    def equation(tau):
        C, V, _ = moments(tau)
        return tau * tau - C / V

    hi = 1.0
    while equation(hi) < 0:
        hi *= 2.0
    tau = brentq(equation, 1e-8, hi)
    C, V, r = moments(tau)
    obj = math.sqrt(C * V)

    def objective(rv):
        rv = np.clip(rv, 1e-8, 1.0)
        return (c0 + float(np.mean(cc * rv))) * float(np.mean(ww / rv))

    fit = minimize(objective, r, method="L-BFGS-B",
                   bounds=[(1e-8, 1.0)] * n_bins,
                   options={"ftol": 1e-13, "maxiter": 5000})
    return {
        "bins": n_bins,
        "tau": float(tau),
        "target_C": C,
        "target_V": V,
        "sqrt_CV": obj,
        "direct_optimizer_sqrt_CV": math.sqrt(float(fit.fun)),
        "direct_optimizer_success": bool(fit.success),
        "max_abs_propensity_difference": float(np.max(np.abs(fit.x - r))),
        "minimum_r": float(np.min(r)),
        "maximum_r": float(np.max(r))
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", default="")
    args = parser.parse_args()
    result = {
        "date": "2026-12-06",
        "status": "synthetic nonparametric local-design calculation; no BOF validation",
        "continuous_solution": solve_continuous(),
        "discretization_and_direct_optimization": [
            discretized(n) for n in [20, 40, 80, 160, 320]
        ]
    }
    output = json.dumps(result, indent=2)
    print(output)
    if args.output:
        path = Path(args.output)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(output + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
