#!/usr/bin/env python3
"""Stage 26: critical target-channel heterogeneity and local cost asymptotics.

This script reproduces the local Fisher-information quadratic program and
checks its coefficient against finite-delta nonlinear inner optimizations at
one fixed (asymptotically optimal) expenditure allocation.

The finite-delta checks are numerical diagnostics only. They are not a global
certificate for the nonlinear max-min game and do not use directed rounding.

Requires: Python 3, NumPy, SciPy.
Run:
  python scripts/stage26_critical_heterogeneity.py \
      --output results/stage26_critical_heterogeneity/summary.json
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
from scipy.optimize import minimize, root

# Synthetic benchmark inherited from Stage 24.
Q_SAFE = 0.30
Q_THRESHOLD = 0.35
F0 = 0.10
S0 = 0.90
PI_MINUS0 = 0.05
PI_PLUS0 = 0.90
COSTS = np.array([0.30, 0.20, 0.20, 2.0, 2.0], dtype=float)
ACTION_NAMES = ["target_proxy", "negative_proxy", "positive_proxy",
                "negative_paired", "positive_paired"]
KAPPA0 = S0 - F0
P_TRUE = np.array([
    F0 + KAPPA0 * Q_SAFE,
    F0 + KAPPA0 * PI_MINUS0,
    F0 + KAPPA0 * PI_PLUS0,
])
DELTA_CRIT = (Q_THRESHOLD - Q_SAFE) * KAPPA0


def bernoulli_kl(p: float, x: float) -> float:
    if not (0.0 < p < 1.0):
        raise ValueError("The reference Bernoulli probability must be interior.")
    if x <= 0.0 or x >= 1.0:
        return float("inf")
    return float(p * np.log(p / x) + (1.0 - p) * np.log((1.0 - p) / (1.0 - x)))


def joint_law(pi: float, f: float, s: float) -> np.ndarray:
    return np.array([pi * s, pi * (1.0 - s),
                     (1.0 - pi) * f, (1.0 - pi) * (1.0 - f)])


def categorical_kl(p: np.ndarray, x: np.ndarray) -> float:
    mask = p > 0.0
    if np.any(x[mask] <= 0.0):
        return float("inf")
    return float(np.sum(p[mask] * np.log(p[mask] / x[mask])))


def action_laws(theta: np.ndarray) -> list[np.ndarray]:
    """theta=(q,f,s,pi_minus,pi_plus,f_target,s_target)."""
    q, f, s, pi_m, pi_p, f_t, s_t = map(float, theta)
    return [
        np.array([f_t + (s_t - f_t) * q]),
        np.array([f + (s - f) * pi_m]),
        np.array([f + (s - f) * pi_p]),
        joint_law(pi_m, f, s),
        joint_law(pi_p, f, s),
    ]


def action_divergences(theta: np.ndarray) -> np.ndarray:
    laws = action_laws(theta)
    return np.array([
        bernoulli_kl(P_TRUE[0], float(laws[0][0])),
        bernoulli_kl(P_TRUE[1], float(laws[1][0])),
        bernoulli_kl(P_TRUE[2], float(laws[2][0])),
        categorical_kl(joint_law(PI_MINUS0, F0, S0), laws[3]),
        categorical_kl(joint_law(PI_PLUS0, F0, S0), laws[4]),
    ])


def local_fisher_matrices() -> np.ndarray:
    """F_a in coordinates y=(df, ds, dpi_minus, dpi_plus, dt_target).

    dt_target is the first-order change in the target proxy success probability.
    Each KL divergence has expansion 0.5 * y' F_a y + o(||y||^2), after
    applying the target-channel tangent constraints.
    """
    f, s = F0, S0
    pm, pp = PI_MINUS0, PI_PLUS0
    kappa = s - f
    p_t, p_m, p_p = P_TRUE
    F = np.zeros((5, 5, 5), dtype=float)

    # Target proxy: its only local observable coordinate is dt_target.
    F[0, 4, 4] = 1.0 / (p_t * (1.0 - p_t))

    # Negative and positive anchor proxy Bernoulli observations.
    g_m = np.array([1.0 - pm, pm, kappa, 0.0, 0.0])
    g_p = np.array([1.0 - pp, pp, 0.0, kappa, 0.0])
    F[1] = np.outer(g_m, g_m) / (p_m * (1.0 - p_m))
    F[2] = np.outer(g_p, g_p) / (p_p * (1.0 - p_p))

    # Paired (V,G) anchor observations; exact KL chain rule gives diagonal
    # Fisher information in prevalence, sensitivity, and false-positive rate.
    F[3, 0, 0] = (1.0 - pm) / (f * (1.0 - f))
    F[3, 1, 1] = pm / (s * (1.0 - s))
    F[3, 2, 2] = 1.0 / (pm * (1.0 - pm))

    F[4, 0, 0] = (1.0 - pp) / (f * (1.0 - f))
    F[4, 1, 1] = pp / (s * (1.0 - s))
    F[4, 3, 3] = 1.0 / (pp * (1.0 - pp))
    return F


FISHER = local_fisher_matrices()
# With dq=0, the two target-channel drift constraints imply
# dt_target - (1-q_th) df - q_th ds >= 1 after scaling by epsilon.
A_LOCAL = np.array([-(1.0 - Q_THRESHOLD), -Q_THRESHOLD, 0.0, 0.0, 1.0])


def local_inner(w: np.ndarray) -> tuple[float, np.ndarray, np.ndarray, np.ndarray]:
    """Closed-form local QP solution for a fixed expenditure allocation."""
    H = np.einsum("a,aij->ij", w / COSTS, FISHER)
    if np.min(np.linalg.eigvalsh(H)) <= 0.0:
        raise ValueError("The reduced information matrix is not positive definite.")
    Hinv_a = np.linalg.solve(H, A_LOCAL)
    denom = float(A_LOCAL @ Hinv_a)
    y = Hinv_a / denom
    value = 0.5 / denom
    gradient = np.array([
        0.5 * y @ (FISHER[a] / COSTS[a]) @ y for a in range(5)
    ])
    return value, y, gradient, H


def optimize_local_game() -> dict:
    """Maximize the concave local value function over the expenditure simplex."""
    w0 = np.array([0.4390, 0.1031, 0.0453, 0.2478, 0.1648])

    def objective(w: np.ndarray) -> float:
        return -local_inner(w)[0]

    def jacobian(w: np.ndarray) -> np.ndarray:
        return -local_inner(w)[2]

    constraints = [{
        "type": "eq",
        "fun": lambda w: float(np.sum(w) - 1.0),
        "jac": lambda w: np.ones(5),
    }]
    fit = minimize(
        objective, w0, jac=jacobian,
        bounds=[(1e-9, 1.0)] * 5,
        constraints=constraints, method="SLSQP",
        options={"ftol": 1e-14, "maxiter": 2000},
    )
    if not fit.success:
        raise RuntimeError(f"Local outer optimization failed: {fit.message}")

    # Refine the interior KKT equal-gradient equations with a root solver.
    def equal_gradient(x: np.ndarray) -> np.ndarray:
        w = np.r_[x, 1.0 - np.sum(x)]
        return local_inner(w)[2][:4] - local_inner(w)[2][4]

    refined = root(equal_gradient, fit.x[:4], tol=1e-12)
    w = np.r_[refined.x, 1.0 - np.sum(refined.x)]
    if (not refined.success or np.min(w) <= 0.0
            or abs(float(np.sum(w)) - 1.0) > 1e-10):
        raise RuntimeError("Interior KKT refinement failed or left the simplex.")

    value, y, gradient, H = local_inner(w)
    # The q-direction multiplier is positive, so dq=0 is indeed active.
    multiplier_drift = 2.0 * value
    multiplier_q = KAPPA0 * multiplier_drift
    # The target-channel drift constraints can both bind: df_T=df+1, ds_T=ds+1.
    local_path = np.array([
        0.0, y[0], y[1], y[2], y[3], y[0] + 1.0, y[1] + 1.0
    ])

    return {
        "weights_expenditure_shares": w.tolist(),
        "local_rate_coefficient": float(value),
        "K_in_K_over_2_convention": float(2.0 * value),
        "inverse_local_rate_coefficient": float(1.0 / value),
        "local_direction_dq_df_ds_dpi_minus_dpi_plus_dt_target": y.tolist(),
        "feasible_parameter_direction_dq_df_ds_dpi_minus_dpi_plus_dfT_dsT": local_path.tolist(),
        "per_action_outer_gradients": gradient.tolist(),
        "max_gradient_spread": float(np.max(gradient) - np.min(gradient)),
        "inner_drift_constraint_multiplier": float(multiplier_drift),
        "inner_q_boundary_multiplier": float(multiplier_q),
        "reduced_information_eigenvalues": np.linalg.eigvalsh(H).tolist(),
        "local_kkt_residual_inf": float(np.max(np.abs(equal_gradient(w[:4])))),
    }


def finite_delta_inner(delta: float, w: np.ndarray, local: dict) -> dict:
    """Nonlinear fixed-design inner minimization; diagnostic, not global proof."""
    eps = DELTA_CRIT - delta
    y = np.asarray(local["local_direction_dq_df_ds_dpi_minus_dpi_plus_dt_target"])
    df, ds, dpi_m, dpi_p, _dt = y
    zbase = np.array([
        Q_THRESHOLD, F0, S0, PI_MINUS0, PI_PLUS0,
        F0 - DELTA_CRIT, S0 - DELTA_CRIT,
    ])
    direction = np.array([0.0, df, ds, dpi_m, dpi_p, df + 1.0, ds + 1.0])
    z0 = zbase + eps * direction

    bounds = [
        (Q_THRESHOLD, 1.0 - 1e-8), (1e-8, 1.0 - 1e-8),
        (1e-8, 1.0 - 1e-8), (1e-8, 0.10), (0.85, 1.0 - 1e-8),
        (1e-8, 1.0 - 1e-8), (1e-8, 1.0 - 1e-8),
    ]
    constraints = [
        {"type": "ineq", "fun": lambda z: z[2] - z[1]},
        {"type": "ineq", "fun": lambda z: z[5] - z[1] + delta},
        {"type": "ineq", "fun": lambda z: delta - (z[5] - z[1])},
        {"type": "ineq", "fun": lambda z: z[6] - z[2] + delta},
        {"type": "ineq", "fun": lambda z: delta - (z[6] - z[2])},
        {"type": "ineq", "fun": lambda z: z[6] - z[5]},
    ]
    result = minimize(
        lambda z: float((w / COSTS) @ action_divergences(z)),
        z0, method="SLSQP", bounds=bounds, constraints=constraints,
        options={"ftol": 1e-14, "maxiter": 3000},
    )
    min_slack = min(float(c["fun"](result.x)) for c in constraints)
    if not result.success or min_slack < -1e-8:
        raise RuntimeError(
            f"Finite-delta inner diagnostic failed at epsilon={eps}: {result.message}; slack={min_slack}"
        )
    value = float((w / COSTS) @ action_divergences(result.x))
    return {
        "epsilon": float(eps),
        "delta": float(delta),
        "fixed_design_inner_value": value,
        "value_over_epsilon_squared": float(value / (eps * eps)),
        "optimizer_success": bool(result.success),
        "minimum_constraint_slack": min_slack,
        "alternative_parameter": result.x.tolist(),
    }


def verify_critical_equivalence() -> dict:
    safe = np.array([Q_SAFE, F0, S0, PI_MINUS0, PI_PLUS0, F0, S0])
    unsafe = np.array([
        Q_THRESHOLD, F0, S0, PI_MINUS0, PI_PLUS0,
        F0 - DELTA_CRIT, S0 - DELTA_CRIT,
    ])
    laws_safe = action_laws(safe)
    laws_unsafe = action_laws(unsafe)
    max_difference = max(
        float(np.max(np.abs(a - b))) for a, b in zip(laws_safe, laws_unsafe)
    )
    return {
        "critical_delta": float(DELTA_CRIT),
        "safe_target_proxy_rate": float(P_TRUE[0]),
        "critical_unsafe_target_proxy_rate": float(laws_unsafe[0][0]),
        "max_action_law_absolute_difference": max_difference,
        "exact_same_law_numerically": bool(max_difference < 1e-14),
    }


def main() -> None:
    parser = argparse.ArgumentParser()
    parser.add_argument(
        "--output", default="",
        help="Optional JSON output path; parent directories are created.",
    )
    parser.add_argument(
        "--no-finite-check", action="store_true",
        help="Skip nonlinear fixed-design finite-delta diagnostics.",
    )
    args = parser.parse_args()

    local = optimize_local_game()
    equivalence = verify_critical_equivalence()
    finite_checks = []
    if not args.no_finite_check:
        w = np.asarray(local["weights_expenditure_shares"])
        for eps in [0.02, 0.01, 0.005, 0.002, 0.001]:
            finite_checks.append(finite_delta_inner(DELTA_CRIT - eps, w, local))

    result = {
        "stage": 25,
        "title": "Critical target-channel heterogeneity and local cost asymptotics",
        "benchmark": {
            "q_safe": Q_SAFE, "q_threshold": Q_THRESHOLD,
            "f0": F0, "s0": S0,
            "pi_minus0": PI_MINUS0, "pi_plus0": PI_PLUS0,
            "action_costs": COSTS.tolist(),
            "true_proxy_rates_target_minus_plus": P_TRUE.tolist(),
        },
        "critical_equivalence": equivalence,
        "local_asymptotic_game": local,
        "finite_delta_fixed_design_checks": finite_checks,
        "status": (
            "The critical radius and local Fisher-QP coefficient are reproduced. "
            "Finite-delta checks optimize the inner problem only at the limiting "
            "allocation and are numerical diagnostics, not a global certificate. "
            "The quadratic KL/Fisher expansion is standard local asymptotic "
            "machinery; novelty is not established."
        ),
    }
    output = json.dumps(result, indent=2, ensure_ascii=False)
    print(output)
    if args.output:
        path = Path(args.output)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(output + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
