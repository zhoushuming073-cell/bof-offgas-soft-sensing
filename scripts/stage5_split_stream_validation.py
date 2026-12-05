"""Stage 5 split-stream calibration/audit/risk-certification simulation.

Run: python scripts/stage5_split_stream_validation.py
Dependencies: NumPy.
All data are synthetic. This validates the stated algebra and one finite-sample
design; it is not BOF performance evidence or a proof of the Hoeffding bounds.
"""
from math import log, sqrt
import numpy as np

SEED = 20261206
REPS = 5000
K = 3
PI = np.array([0.1, 0.2, 0.7])
SUPPORT_LO = np.full(K, -0.5)
SUPPORT_HI = np.full(K, 0.5)
RISK_RANGE = SUPPORT_HI - SUPPORT_LO
BASE_RADIUS = np.full(K, 0.02)
VIOLATION_RATE = np.array([0.01, 0.01, 0.50])
CAL_RANGE = np.full(K, 0.20)
N_CAL = 10_000
N_AUDIT = 10_000
DELTA_CAL = 0.01
DELTA_AUDIT = 0.01
ALPHA = 0.05
BETA = 0.05
GAMMA = 0.175
GAMMA_DESIGN = 0.170
C_CAL = np.full(K, 0.0001)
C_AUDIT = np.full(K, 0.0001)
C_RISK = np.ones(K)


def threshold(width, gamma, pi=PI, ranges=RISK_RANGE, costs=C_RISK):
    """Solve sum pi_j R_j min(W_j/R_j, t sqrt(c_j)) = gamma."""
    w = pi * ranges
    z = width / ranges
    total = float(np.sum(w * z))
    if gamma >= total:
        return None
    lo, hi = 0.0, float(np.max(z / np.sqrt(costs)))
    for _ in range(64):
        mid = (lo + hi) / 2
        value = float(np.sum(w * np.minimum(z, mid * np.sqrt(costs))))
        if value < gamma:
            lo = mid
        else:
            hi = mid
    return (lo + hi) / 2


def one_world(rng, violation_mean):
    """Run REPS independent replications for one fixed world."""
    alpha_r = ALPHA - DELTA_CAL - DELTA_AUDIT
    beta_r = BETA - DELTA_CAL - DELTA_AUDIT
    l_cal = log(2 * K / DELTA_CAL)
    l_audit = log(2 * K / DELTA_AUDIT)
    l_alpha = log(2 / alpha_r)
    l_beta = log(1 / beta_r)

    # Calibration observations are +/- CAL_RANGE/2 with mean m_j=0.
    cal_plus = rng.binomial(N_CAL, 0.5, size=(REPS, K))
    m_hat = CAL_RANGE * (cal_plus / N_CAL - 0.5)
    u_cal = CAL_RANGE * np.sqrt(l_cal / (2 * N_CAL))

    # Independent randomized target-unit audits.
    audit_count = rng.binomial(N_AUDIT, VIOLATION_RATE, size=(REPS, K))
    q_hat = audit_count / N_AUDIT
    v_audit = sqrt(l_audit / (2 * N_AUDIT))
    q_bar = np.minimum(1.0, q_hat + v_audit)

    a0 = np.maximum(SUPPORT_LO, m_hat - BASE_RADIUS - u_cal)
    b0 = np.minimum(SUPPORT_HI, m_hat + BASE_RADIUS + u_cal)
    inconsistent = a0 > b0
    a0 = np.where(inconsistent, SUPPORT_LO, a0)
    b0 = np.where(inconsistent, SUPPORT_HI, b0)

    lower_s = (1 - q_bar) * a0 + q_bar * SUPPORT_LO
    upper_s = (1 - q_bar) * b0 + q_bar * SUPPORT_HI
    width = upper_s - lower_s

    # True non-violating means are zero; violating means are violation_mean.
    theta = VIOLATION_RATE * violation_mean
    delta = float(PI @ theta)

    false_pos = false_neg = correct = abstain = 0
    structural_cover = calibration_cover = audit_cover = 0
    total_risk_labels = selected_count = interval_cover = 0
    for i in range(REPS):
        t = threshold(width[i], GAMMA_DESIGN)
        if t is None:
            selected = np.zeros(K, dtype=bool)
        else:
            selected = width[i] / RISK_RANGE > t * np.sqrt(C_RISK) + 1e-12

        omitted_width = float(PI[~selected] @ width[i, ~selected])
        a_cost = float(np.sum(
            PI[selected] * RISK_RANGE[selected] * np.sqrt(C_RISK[selected])
        ))
        n_risk = np.zeros(K, dtype=int)
        if selected.any():
            c_risk = (
                a_cost**2 * (sqrt(l_alpha) + sqrt(l_beta))**2
                / (2 * (GAMMA_DESIGN - omitted_width)**2)
            )
            n_risk[selected] = np.ceil(
                c_risk
                * (PI[selected] * RISK_RANGE[selected] / np.sqrt(C_RISK[selected]))
                / a_cost
            ).astype(int)

        v_stat = float(np.sum(
            (PI[selected] * RISK_RANGE[selected])**2 / n_risk[selected]
        )) if selected.any() else 0.0
        e_alpha = sqrt(v_stat * l_alpha / 2)
        e_beta = sqrt(v_stat * l_beta / 2)

        # D is +/- 0.5 with P(D=+0.5)=0.5+theta_j.
        # Risk labels are a separate stream from calibration and audits.
        p_plus = np.clip(0.5 + theta, 0.0, 1.0)
        successes = rng.binomial(n_risk, p_plus)
        d_bar = np.zeros(K)
        observed = n_risk > 0
        d_bar[observed] = successes[observed] / n_risk[observed] - 0.5

        center = (lower_s[i] + upper_s[i]) / 2
        estimate = float(
            PI[~selected] @ center[~selected]
            + PI[selected] @ d_bar[selected]
        )
        b_struct = omitted_width / 2
        lo = estimate - b_struct - e_alpha
        hi = estimate + b_struct + e_alpha

        if lo > 0:
            decision = 1
        elif hi < 0:
            decision = -1
        else:
            decision = 0

        false_pos += int(delta <= 0 and decision == 1)
        false_neg += int(delta >= 0 and decision == -1)
        correct += int((delta >= GAMMA and decision == 1)
                       or (delta <= -GAMMA and decision == -1))
        abstain += int(decision == 0)
        structural_cover += int(np.all(
            (theta >= lower_s[i]) & (theta <= upper_s[i])
        ))
        calibration_cover += int(np.all(np.abs(m_hat[i]) <= u_cal))
        audit_cover += int(np.all(VIOLATION_RATE <= q_bar[i]))
        interval_cover += int(lo <= delta <= hi)
        total_risk_labels += int(n_risk.sum())
        selected_count += int(selected.sum())

    return {
        "delta": delta,
        "false_positive_rate": false_pos / REPS,
        "false_negative_rate": false_neg / REPS,
        "correct_certificate_rate": correct / REPS,
        "abstention_rate": abstain / REPS,
        "structural_interval_coverage": structural_cover / REPS,
        "calibration_event_coverage": calibration_cover / REPS,
        "audit_event_coverage": audit_cover / REPS,
        "final_interval_coverage": interval_cover / REPS,
        "mean_selected_risk_strata": selected_count / REPS,
        "mean_full_risk_labels": total_risk_labels / REPS,
    }


def main():
    rng = np.random.default_rng(SEED)
    worlds = {
        "null": np.zeros(K),
        "positive_margin": np.array([0.0, 0.0, 0.5]),
        "negative_margin": np.array([0.0, 0.0, -0.5]),
    }
    results = {
        name: one_world(rng, violation_mean)
        for name, violation_mean in worlds.items()
    }

    alpha_r = ALPHA - DELTA_CAL - DELTA_AUDIT
    beta_r = BETA - DELTA_CAL - DELTA_AUDIT
    ksum = sqrt(log(2 / alpha_r)) + sqrt(log(1 / beta_r))
    label_only_cost = ksum**2 / (2 * GAMMA_DESIGN**2)
    calibration_cost = K * N_CAL * C_CAL[0]
    audit_cost = K * N_AUDIT * C_AUDIT[0]
    split_total = (
        calibration_cost + audit_cost
        + results["positive_margin"]["mean_full_risk_labels"] * C_RISK[0]
    )

    print(f"seed={SEED}, reps={REPS}, K={K}")
    print(f"n_cal/stratum={N_CAL}, n_audit/stratum={N_AUDIT}")
    print(f"delta_C={DELTA_CAL}, delta_A={DELTA_AUDIT}, "
          f"alpha_R={alpha_r}, beta_R={beta_r}")
    print(f"gamma={GAMMA}, design_gamma={GAMMA_DESIGN}")
    for name, row in results.items():
        print(name, row)
    print("cost illustration (hypothetical unit costs):")
    print("calibration_cost", calibration_cost)
    print("audit_cost", audit_cost)
    print("mean_risk_label_cost",
          results["positive_margin"]["mean_full_risk_labels"])
    print("split_stream_total", split_total)
    print("direct_label_only_continuous_upper", label_only_cost)
    print("relative_saving", 1 - split_total / label_only_cost)


if __name__ == "__main__":
    main()
