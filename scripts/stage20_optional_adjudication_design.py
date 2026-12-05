#!/usr/bin/env python3
"""Stage 20: optional anchor adjudication, pairwise KL lower bound, and local design.

Requires numpy and scipy. All numbers are synthetic.
Run:
  python scripts/stage20_optional_adjudication_design.py
  python scripts/stage20_optional_adjudication_design.py --output results/stage20_optional_adjudication/summary.json
"""
import argparse
import json
from pathlib import Path
import numpy as np
from scipy.optimize import minimize


def bern_kl(p, q):
    p = float(np.clip(p, 1e-12, 1 - 1e-12))
    q = float(np.clip(q, 1e-12, 1 - 1e-12))
    return p * np.log(p / q) + (1 - p) * np.log((1 - p) / (1 - q))


def cat_kl(p, q):
    p = np.asarray(p, dtype=float)
    q = np.asarray(q, dtype=float)
    mask = p > 0
    if np.any(q[mask] <= 0):
        return float("inf")
    return float(np.sum(p[mask] * np.log(p[mask] / q[mask])))


def observable(theta):
    q, f, s, pi_m, pi_p = map(float, theta)
    k = s - f
    return {
        "T": f + k * q,
        "M": f + k * pi_m,
        "P": f + k * pi_p,
        "MP": np.array([pi_m * s, pi_m * (1 - s),
                        (1 - pi_m) * f, (1 - pi_m) * (1 - f)]),
        "PP": np.array([pi_p * s, pi_p * (1 - s),
                        (1 - pi_p) * f, (1 - pi_p) * (1 - f)]),
    }


def fisher_actions(theta):
    q, f, s, pi_m, pi_p = map(float, theta)
    k = s - f
    mats = []

    p_t = f + k * q
    g_t = np.array([k, 1 - q, q, 0, 0], dtype=float)
    mats.append(np.outer(g_t, g_t) / (p_t * (1 - p_t)))

    p_m = f + k * pi_m
    g_m = np.array([0, 1 - pi_m, pi_m, k, 0], dtype=float)
    mats.append(np.outer(g_m, g_m) / (p_m * (1 - p_m)))

    p_p = f + k * pi_p
    g_p = np.array([0, 1 - pi_p, pi_p, 0, k], dtype=float)
    mats.append(np.outer(g_p, g_p) / (p_p * (1 - p_p)))

    probs_m = np.array([pi_m * s, pi_m * (1 - s),
                        (1 - pi_m) * f, (1 - pi_m) * (1 - f)])
    grads_m = np.array([
        [0, 0, pi_m, s, 0],
        [0, 0, -pi_m, 1 - s, 0],
        [0, 1 - pi_m, 0, -f, 0],
        [0, -(1 - pi_m), 0, -(1 - f), 0],
    ], dtype=float)
    i_m = sum(np.outer(g, g) / prob for g, prob in zip(grads_m, probs_m))
    mats.append(i_m)

    probs_p = np.array([pi_p * s, pi_p * (1 - s),
                        (1 - pi_p) * f, (1 - pi_p) * (1 - f)])
    grads_p = np.array([
        [0, 0, pi_p, 0, s],
        [0, 0, -pi_p, 0, 1 - s],
        [0, 1 - pi_p, 0, 0, -f],
        [0, -(1 - pi_p), 0, 0, -(1 - f)],
    ], dtype=float)
    i_p = sum(np.outer(g, g) / prob for g, prob in zip(grads_p, probs_p))
    mats.append(i_p)

    return np.asarray(mats)


def efficient_information(info):
    i_qq = info[0, 0]
    i_qn = info[0, 1:]
    i_nn = info[1:, 1:]
    return float(i_qq - i_qn @ np.linalg.pinv(i_nn) @ i_qn)


def optimize_design(theta, costs):
    mats = fisher_actions(theta)
    costs = np.asarray(costs, dtype=float)

    def score(w):
        info = np.tensordot(w, mats, axes=1)
        return efficient_information(info) / float(w @ costs)

    best = None
    starts = [
        np.ones(5) / 5,
        np.array([0.6, 0.2, 0.1, 0.06, 0.04]),
        np.array([0.4, 0.3, 0.1, 0.1, 0.1]),
    ]
    for start in starts:
        fit = minimize(
            lambda w: -score(w),
            x0=start,
            method="SLSQP",
            bounds=[(1e-8, 1.0)] * 5,
            constraints=[{"type": "eq", "fun": lambda w: np.sum(w) - 1}],
            options={"ftol": 1e-12, "maxiter": 5000},
        )
        if fit.success and (best is None or score(fit.x) > score(best.x)):
            best = fit
    if best is None:
        raise RuntimeError("five-action design optimization failed")

    w = best.x
    info = np.tensordot(w, mats, axes=1)
    avg_cost = float(w @ costs)
    eff = efficient_information(info)
    proxy_w = np.array([1 / 3, 1 / 3, 1 / 3, 0, 0])
    proxy_info = np.tensordot(proxy_w, mats, axes=1)
    return {
        "success": bool(best.success),
        "weights": w.tolist(),
        "cost_shares": (w * costs / avg_cost).tolist(),
        "average_cost_per_observation": avg_cost,
        "efficient_information_per_observation": eff,
        "efficient_information_per_cost": eff / avg_cost,
        "fisher_matrix_rank": int(np.linalg.matrix_rank(info)),
        "fisher_matrix_eigenvalues": np.linalg.eigvalsh(info).tolist(),
        "proxy_only_fisher_rank": int(np.linalg.matrix_rank(proxy_info)),
        "proxy_only_efficient_information": efficient_information(proxy_info),
        "local_cost_coefficient_delta_0_05_per_log_alpha":
            2 / ((eff / avg_cost) * 0.05 ** 2),
        "profile_kl_checks": profile_kl(theta, w, [0.05]),
    }


def profile_kl(theta, weights, deltas):
    true_obs = observable(theta)
    rows = []
    for delta in deltas:
        q0 = float(theta[0] + delta)

        def objective(z):
            alt = observable(z)
            div = np.array([
                bern_kl(true_obs["T"], alt["T"]),
                bern_kl(true_obs["M"], alt["M"]),
                bern_kl(true_obs["P"], alt["P"]),
                cat_kl(true_obs["MP"], alt["MP"]),
                cat_kl(true_obs["PP"], alt["PP"]),
            ])
            return float(weights @ div)

        x0 = np.array(theta, dtype=float)
        x0[0] = q0
        fit = minimize(
            objective,
            x0=x0,
            method="SLSQP",
            bounds=[(1e-5, 1 - 1e-5), (1e-5, 0.4999),
                    (0.5001, 1 - 1e-5), (1e-5, 1 - 1e-5),
                    (1e-5, 1 - 1e-5)],
            constraints=[{"type": "eq", "fun": lambda z: z[0] - q0}],
            options={"ftol": 1e-13, "maxiter": 5000},
        )
        info = np.tensordot(weights, fisher_actions(theta), axes=1)
        approx = 0.5 * efficient_information(info) * delta ** 2
        rows.append({
            "delta": delta,
            "null_q": q0,
            "success": bool(fit.success),
            "profile_kl_exact_per_observation": float(fit.fun),
            "profile_kl_quadratic_per_observation": float(approx),
            "exact_over_quadratic": float(fit.fun / approx),
            "least_favourable_parameter": fit.x.tolist(),
        })
    return rows


def pairwise_adjudication_bound():
    safe = np.array([0.26, 0.132, 0.932, 0.01, 0.86])
    unsafe = np.array([0.35470588235294126, 0.072, 0.8275555555555555, 0.09, 0.99])
    os, ou = observable(safe), observable(unsafe)
    d_m = cat_kl(os["MP"], ou["MP"])
    d_p = cat_kl(os["PP"], ou["PP"])
    return {
        "q0": 0.32,
        "safe_parameter": safe.tolist(),
        "unsafe_parameter": unsafe.tolist(),
        "safe_proxy_rates": [os["T"], os["M"], os["P"]],
        "unsafe_proxy_rates": [ou["T"], ou["M"], ou["P"]],
        "max_abs_proxy_rate_difference": float(np.max(np.abs(
            np.array([os["T"], os["M"], os["P"]]) -
            np.array([ou["T"], ou["M"], ou["P"]])
        ))),
        "negative_paired_kl_safe_to_unsafe": d_m,
        "positive_paired_kl_safe_to_unsafe": d_p,
        "paired_count_lower_bound_per_kl": 1 / max(d_m, d_p),
        "paired_cost_lower_bound_per_kl_if_both_cost_2":
            2 / max(d_m, d_p),
    }


def separate_anchor_necessity():
    # Pair A: the negative cohort is pure V=0, so only positive paired adjudication differs.
    safe_a = np.array([0.25, 0.10, 0.90, 0.0, 0.75])
    unsafe_a = np.array([0.2 / 0.65, 0.10, 0.75, 0.0, 0.6 / 0.65])
    os_a, ou_a = observable(safe_a), observable(unsafe_a)
    d_plus = cat_kl(os_a["PP"], ou_a["PP"])

    # Pair B: the positive cohort is pure V=1, so only negative paired adjudication differs.
    safe_b = np.array([0.25, 0.10, 0.90, 0.125, 1.0])
    unsafe_b = np.array([0.28 / 0.88, 0.02, 0.90, 0.18 / 0.88, 1.0])
    os_b, ou_b = observable(safe_b), observable(unsafe_b)
    d_minus = cat_kl(os_b["MP"], ou_b["MP"])

    def rates(obs):
        return [obs["T"], obs["M"], obs["P"]]

    return {
        "q0": 0.28,
        "purity_bounds": {"pi_minus": [0.0, 0.25], "pi_plus": [0.70, 1.0]},
        "positive_paired_action_necessary": {
            "safe_parameter": safe_a.tolist(),
            "unsafe_parameter": unsafe_a.tolist(),
            "safe_proxy_rates": rates(os_a),
            "unsafe_proxy_rates": rates(ou_a),
            "max_abs_proxy_rate_difference": float(np.max(np.abs(np.asarray(rates(os_a)) - np.asarray(rates(ou_a))))),
            "negative_paired_kl": cat_kl(os_a["MP"], ou_a["MP"]),
            "positive_paired_kl": d_plus,
            "positive_paired_count_lower_bound_per_log_alpha": 1.0 / d_plus,
            "positive_paired_cost_lower_bound_per_log_alpha_if_cost_2": 2.0 / d_plus,
        },
        "negative_paired_action_necessary": {
            "safe_parameter": safe_b.tolist(),
            "unsafe_parameter": unsafe_b.tolist(),
            "safe_proxy_rates": rates(os_b),
            "unsafe_proxy_rates": rates(ou_b),
            "max_abs_proxy_rate_difference": float(np.max(np.abs(np.asarray(rates(os_b)) - np.asarray(rates(ou_b))))),
            "negative_paired_kl": d_minus,
            "positive_paired_kl": cat_kl(os_b["PP"], ou_b["PP"]),
            "negative_paired_count_lower_bound_per_log_alpha": 1.0 / d_minus,
            "negative_paired_cost_lower_bound_per_log_alpha_if_cost_2": 2.0 / d_minus,
        },
        "scope": "Both paired action types are separately necessary for a uniform guarantee when the purity parameter space includes pi_minus=0 and pi_plus=1; not necessarily at every interior point.",
    }


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--output", default="")
    args = ap.parse_args()

    theta = np.array([0.30, 0.10, 0.90, 0.05, 0.90])
    costs = [0.30, 0.20, 0.20, 2.0, 2.0]
    result = {
        "status": "synthetic five-action local design; no BOF validation",
        "true_parameter_q_f_s_pi_minus_pi_plus": theta.tolist(),
        "action_order": ["target_proxy", "negative_proxy", "positive_proxy",
                         "negative_paired_VG", "positive_paired_VG"],
        "costs": costs,
        "pairwise_adjudication_lower_bound": pairwise_adjudication_bound(),
        "separate_anchor_necessity": separate_anchor_necessity(),
        "local_optimal_design": optimize_design(theta, costs),
    }
    output = json.dumps(result, indent=2)
    print(output)
    if args.output:
        path = Path(args.output)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(output + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
