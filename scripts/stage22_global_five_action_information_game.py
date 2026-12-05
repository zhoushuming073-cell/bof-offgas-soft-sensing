#!/usr/bin/env python3
"""Stage 22: numerical global five-action characteristic-cost game.

The model has three Bernoulli proxy actions and two paired (V,G) anchor
actions. The outer design variable is an expenditure share, not a sample
share. The exchange algorithm uses a restricted-game LP and multistart
best-response optimization.

Requires numpy and scipy. All inputs/results in this script are synthetic.
The numerical exchange residual is a convergence diagnostic, not a formal
global-optimality certificate.
"""
import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import differential_evolution, linprog, minimize
from scipy.special import xlogy
from scipy.stats import qmc


ACTION_NAMES = [
    "target_proxy",
    "negative_proxy",
    "positive_proxy",
    "negative_paired_VG",
    "positive_paired_VG",
]


def kl_bernoulli(p, q):
    """Bernoulli KL with correct 0/1 endpoint conventions."""
    p = float(p)
    q = float(q)
    if not 0.0 <= p <= 1.0 or not 0.0 <= q <= 1.0:
        return np.inf
    with np.errstate(divide="ignore", invalid="ignore"):
        value = (
            xlogy(p, p) - xlogy(p, q)
            + xlogy(1.0 - p, 1.0 - p)
            - xlogy(1.0 - p, 1.0 - q)
        )
    return float(value)


def action_kl(theta, alternative):
    """Five action-wise KL divergences in the fixed action order."""
    q, f, s, pi_m, pi_p = map(float, theta)
    qa, fa, sa, pma, ppa = map(float, alternative)

    k = s - f
    ka = sa - fa
    p = [f + k * q, f + k * pi_m, f + k * pi_p]
    pa = [fa + ka * qa, fa + ka * pma, fa + ka * ppa]
    out = [kl_bernoulli(p[j], pa[j]) for j in range(3)]

    d_minus = kl_bernoulli(pi_m, pma)
    if pi_m > 0.0:
        d_minus += pi_m * kl_bernoulli(s, sa)
    if pi_m < 1.0:
        d_minus += (1.0 - pi_m) * kl_bernoulli(f, fa)
    out.append(d_minus)

    d_plus = kl_bernoulli(pi_p, ppa)
    if pi_p > 0.0:
        d_plus += pi_p * kl_bernoulli(s, sa)
    if pi_p < 1.0:
        d_plus += (1.0 - pi_p) * kl_bernoulli(f, fa)
    out.append(d_plus)
    return np.asarray(out, dtype=float)


def decode_alternative(x):
    """x=(q', f', v', pi_-', pi_+') with s'=f'+(1-f')v'."""
    q, f, v, pi_m, pi_p = map(float, x)
    s = f + (1.0 - f) * v
    return np.asarray([q, f, s, pi_m, pi_p], dtype=float)


def encode_alternative(theta):
    q, f, s, pi_m, pi_p = map(float, theta)
    v = (s - f) / (1.0 - f)
    return np.asarray([q, f, v, pi_m, pi_p], dtype=float)


def candidate_pool(q0, pi_m_max, pi_p_min, n, seed):
    """Latin-hypercube pool over the weak closure, nudged off singular edges."""
    eps = 1e-8
    sampler = qmc.LatinHypercube(d=5, seed=seed)
    u = sampler.random(n)
    lower = np.asarray([q0, eps, eps, eps, pi_p_min + eps])
    upper = np.asarray([1.0 - eps, 1.0 - eps, 1.0 - eps,
                        pi_m_max - eps, 1.0 - eps])
    return [decode_alternative(lower + (upper - lower) * row) for row in u]


def restricted_game(alternatives, theta, costs, action_indices):
    """Solve max_w min_i w.d_i over the current finite alternative pool."""
    dmat = np.asarray([
        action_kl(theta, alt)[action_indices] / costs[action_indices]
        for alt in alternatives
    ])
    k = len(action_indices)
    objective = np.r_[np.zeros(k), -1.0]
    a_ub = np.c_[-dmat, np.ones(len(dmat))]
    b_ub = np.zeros(len(dmat))
    a_eq = np.zeros((1, k + 1))
    a_eq[0, :k] = 1.0
    result = linprog(
        objective,
        A_ub=a_ub,
        b_ub=b_ub,
        A_eq=a_eq,
        b_eq=[1.0],
        bounds=[(0.0, 1.0)] * k + [(0.0, None)],
        method="highs",
    )
    if not result.success:
        raise RuntimeError(f"Restricted game LP failed: {result.message}")
    return result.x[:k], float(result.x[k]), dmat


def solve_game(theta, q0, costs, pi_m_max=0.10, pi_p_min=0.85,
               action_indices=None, n_init=3000, max_iter=60,
               tolerance=1e-8, seed=20261206):
    """Exchange algorithm for the cost-normalized five-action game.

    The LP uses expenditure shares. Best responses are found by multistart
    L-BFGS-B on the latent alternative. This is a numerical global-search
    procedure, not a proof of global optimality.
    """
    if action_indices is None:
        action_indices = np.arange(5)
    action_indices = np.asarray(action_indices, dtype=int)
    theta = np.asarray(theta, dtype=float)
    costs = np.asarray(costs, dtype=float)

    eps = 1e-8
    bounds = [
        (q0, 1.0 - eps),
        (eps, 1.0 - eps),
        (eps, 1.0 - eps),
        (eps, pi_m_max - eps),
        (pi_p_min + eps, 1.0 - eps),
    ]
    rng = np.random.default_rng(seed)
    alternatives = candidate_pool(q0, pi_m_max, pi_p_min, n_init, seed)
    last_best = np.asarray([q0, theta[1], theta[2], theta[3], theta[4]])

    def objective_x(x, expenditure_share):
        alt = decode_alternative(x)
        values = action_kl(theta, alt)[action_indices] / costs[action_indices]
        value = float(expenditure_share @ values)
        return value if np.isfinite(value) else 1e100

    records = []
    for iteration in range(1, max_iter + 1):
        w, lp_value, dmat = restricted_game(
            alternatives, theta, costs, action_indices
        )

        starts = [encode_alternative(last_best)]
        nearest = np.argsort(dmat @ w)[:8]
        for j in nearest:
            starts.append(encode_alternative(alternatives[int(j)]))
        for _ in range(5):
            starts.append(np.asarray([
                rng.uniform(q0, 1.0 - 1e-5),
                rng.uniform(0.01, 0.40),
                rng.uniform(0.20, 0.99),
                rng.uniform(0.001, pi_m_max - 0.001),
                rng.uniform(pi_p_min + 0.001, 0.999),
            ]))

        best = None
        for start in starts:
            start = np.clip(
                start,
                np.asarray([b[0] for b in bounds]),
                np.asarray([b[1] for b in bounds]),
            )
            fit = minimize(
                objective_x,
                start,
                args=(w,),
                method="L-BFGS-B",
                bounds=bounds,
                options={
                    "ftol": 1e-15,
                    "gtol": 1e-12,
                    "maxiter": 3000,
                    "maxls": 100,
                },
            )
            if best is None or fit.fun < best.fun:
                best = fit

        alternative = decode_alternative(best.x)
        best_response_value = float(best.fun)
        residual = float(lp_value - best_response_value)
        records.append({
            "iteration": iteration,
            "restricted_lp_value": float(lp_value),
            "best_response_objective": best_response_value,
            "exchange_residual": residual,
            "expenditure_shares": w.tolist(),
            "best_response": alternative.tolist(),
        })
        last_best = alternative
        alternatives.append(alternative)

        if residual >= 0.0 and residual < tolerance:
            break

    # Re-solve the finite restricted game after the final best-response addition.
    w, lp_value, dmat = restricted_game(
        alternatives, theta, costs, action_indices
    )
    br = minimize(
        objective_x,
        encode_alternative(last_best),
        args=(w,),
        method="L-BFGS-B",
        bounds=bounds,
        options={"ftol": 1e-15, "gtol": 1e-12, "maxiter": 5000, "maxls": 100},
    )
    alternative = decode_alternative(br.x)
    gamma_hat = float(br.fun)

    selected_costs = costs[action_indices]
    count_rates = w / selected_costs
    sample_shares = count_rates / count_rates.sum()
    return {
        "action_indices": action_indices.tolist(),
        "action_names": [ACTION_NAMES[i] for i in action_indices],
        "gamma_numerical_estimate": gamma_hat,
        "characteristic_cost_coefficient": (
            None if gamma_hat <= 0.0 else 1.0 / gamma_hat
        ),
        "restricted_game_lp_value": float(lp_value),
        "exchange_residual": float(lp_value - gamma_hat),
        "expenditure_shares": w.tolist(),
        "sample_count_shares": sample_shares.tolist(),
        "least_favourable_alternative": alternative.tolist(),
        "action_kl": action_kl(theta, alternative)[action_indices].tolist(),
        "action_kl_per_cost": (
            action_kl(theta, alternative)[action_indices] / selected_costs
        ).tolist(),
        "iterations": len(records),
        "iteration_log": records,
        "numerical_warning": (
            "The exchange residual is diagnostic only. Differential evolution/"
            "multi-start local optimization does not certify the global inner minimum."
        ),
    }


def necessity_examples():
    """Exact observational-equivalence pairs under the original purity bounds."""
    safe_pos = np.asarray([0.30, 0.10, 0.90, 0.00, 0.90])
    unsafe_pos = np.asarray([0.32, 0.10, 0.85, 0.00, 0.96])
    safe_neg = np.asarray([0.30, 0.10, 0.90, 0.05, 1.00])
    unsafe_neg = np.asarray([
        0.32, 0.07647058823529412, 0.90,
        0.07714285714285714, 1.00
    ])

    def proxy_rates(theta):
        q, f, s, pi_m, pi_p = map(float, theta)
        k = s - f
        return [f + k * q, f + k * pi_m, f + k * pi_p]

    d_plus = action_kl(safe_pos, unsafe_pos)[4]
    d_minus = action_kl(safe_neg, unsafe_neg)[3]
    return {
        "q0": 0.32,
        "purity_bounds": {"pi_minus": [0.0, 0.10], "pi_plus": [0.85, 1.0]},
        "positive_paired_action_necessary": {
            "safe_parameter": safe_pos.tolist(),
            "unsafe_parameter": unsafe_pos.tolist(),
            "safe_proxy_rates": proxy_rates(safe_pos),
            "unsafe_proxy_rates": proxy_rates(unsafe_pos),
            "negative_paired_KL": float(action_kl(safe_pos, unsafe_pos)[3]),
            "positive_paired_KL": float(d_plus),
            "count_lower_bound_per_kl_1_minus_beta_alpha": float(1.0 / d_plus),
            "cost_lower_bound_per_kl_if_cost_2": float(2.0 / d_plus),
        },
        "negative_paired_action_necessary": {
            "safe_parameter": safe_neg.tolist(),
            "unsafe_parameter": unsafe_neg.tolist(),
            "safe_proxy_rates": proxy_rates(safe_neg),
            "unsafe_proxy_rates": proxy_rates(unsafe_neg),
            "negative_paired_KL": float(d_minus),
            "positive_paired_KL": float(action_kl(safe_neg, unsafe_neg)[4]),
            "count_lower_bound_per_kl_1_minus_beta_alpha": float(1.0 / d_minus),
            "cost_lower_bound_per_kl_if_cost_2": float(2.0 / d_minus),
        },
        "bound": "E[N_a] * d_a >= kl(1-beta, alpha)",
    }


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", default="")
    parser.add_argument("--n-init", type=int, default=3000)
    parser.add_argument("--max-iter", type=int, default=60)
    parser.add_argument("--seed", type=int, default=20261206)
    parser.add_argument("--skip-ablations", action="store_true")
    args = parser.parse_args()

    theta = np.asarray([0.30, 0.10, 0.90, 0.05, 0.90])
    costs = np.asarray([0.30, 0.20, 0.20, 2.00, 2.00])
    full = solve_game(
        theta, 0.32, costs, n_init=args.n_init,
        max_iter=args.max_iter, seed=args.seed
    )
    result = {
        "status": (
            "numerical global-game approximation; synthetic only; no BOF validation"
        ),
        "model": {
            "theta": theta.tolist(),
            "q0": 0.32,
            "costs": costs.tolist(),
            "purity_bounds": {"pi_minus": [0.0, 0.10], "pi_plus": [0.85, 1.0]},
            "action_order": ACTION_NAMES,
            "design_weight_convention": (
                "The LP weights are expenditure shares. Sample shares are proportional to omega_a/c_a."
            ),
        },
        "full_five_action_game": full,
        "separate_anchor_necessity": necessity_examples(),
        "joint_sufficiency": {
            "negative_paired_identifies": "pi_minus from V marginal and f from G|V=0, since 1-pi_minus >= 0.90",
            "positive_paired_identifies": "pi_plus from V marginal and s from G|V=1, since pi_plus >= 0.85",
            "target_proxy_identifies": "q=(p_target-f)/(s-f), since s>f",
            "conclusion": "The target proxy plus both paired anchor actions identify theta on the stated purity rectangle, including endpoints."
        },
    }

    if not args.skip_ablations:
        no_negative = solve_game(
            theta, 0.32, costs, action_indices=[0, 1, 2, 4],
            n_init=max(1500, args.n_init // 2),
            max_iter=args.max_iter, seed=args.seed + 101
        )
        no_positive = solve_game(
            theta, 0.32, costs, action_indices=[0, 1, 2, 3],
            n_init=max(1500, args.n_init // 2),
            max_iter=args.max_iter, seed=args.seed + 202
        )
        result["action_ablations"] = {
            "no_negative_paired": no_negative,
            "no_positive_paired": no_positive,
            "proxy_only_gamma_exactly_zero": {
                "reason": "Stage 20 supplies a safe/unsafe pair with identical three proxy rates."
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
