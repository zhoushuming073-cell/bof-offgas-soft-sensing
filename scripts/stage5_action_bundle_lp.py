"""Stage 5 action-bundle information LP.

Run: python scripts/stage5_action_bundle_lp.py
Dependencies: NumPy, SciPy.
Synthetic finite-action information design; coefficients are asymptotic lower-bound
costs, not observed label counts or BOF costs.
"""
import math
import numpy as np
from scipy.optimize import linprog


def bernoulli_kl(p, q):
    return p * math.log(p / q) + (1 - p) * math.log((1 - p) / (1 - q))


def main():
    # Good parameter: risk p=.65, violation rate q=.10, calibration mean m=.50.
    # Closest null boundaries: p=.50, q=.20, m=.35.
    k_risk = bernoulli_kl(.65, .50)
    k_audit = bernoulli_kl(.10, .20)
    k_cal = bernoulli_kl(.50, .35)

    # Actions: calibration-only C, audit-only A, risk-only R, joint bundle B=(C,A,R).
    # Bundle channels are conditionally independent in this toy model.
    information = np.array([
        [0.0, 0.0, k_risk, k_risk],    # risk-null
        [0.0, k_audit, 0.0, k_audit],  # audit-null
        [k_cal, 0.0, 0.0, k_cal],      # calibration-null
    ])
    costs_sep = np.array([.05, .01, 1.0])
    separate = linprog(
        costs_sep, A_ub=-information[:, :3], b_ub=-np.ones(3),
        bounds=[(0, None)] * 3, method="highs"
    )
    if not separate.success:
        raise RuntimeError(separate.message)

    print("KL per observation:", {
        "risk": k_risk, "audit": k_audit, "calibration": k_cal
    })
    print("separate-only cost coefficient:", separate.fun)
    print("separate-only allocation C,A,R:", separate.x)
    print("separate information constraints:", information[:, :3] @ separate.x)

    for bundle_cost in (.5, .8, 1.06, 1.5):
        costs = np.array([.05, .01, 1.0, bundle_cost])
        result = linprog(
            costs, A_ub=-information, b_ub=-np.ones(3),
            bounds=[(0, None)] * 4, method="highs"
        )
        if not result.success:
            raise RuntimeError(result.message)
        saving = 1 - result.fun / separate.fun
        print({
            "bundle_cost": bundle_cost,
            "joint_lp_cost": result.fun,
            "allocation_C_A_R_B": result.x.tolist(),
            "information_constraints": (information @ result.x).tolist(),
            "relative_saving_vs_separate": saving,
        })


if __name__ == "__main__":
    main()
