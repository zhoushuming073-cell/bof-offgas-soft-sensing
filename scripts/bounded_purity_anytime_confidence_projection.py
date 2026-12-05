#!/usr/bin/env python3
"""Anytime-valid false-safe bounds for a bounded-purity shared-channel model.

Each acquisition stream must produce an iid Bernoulli sequence with a fixed
success probability. Adaptive sampling is allowed by revealing the next
unused observation from the selected stream.

Requires numpy and scipy.
"""
import argparse
import json
import math
from pathlib import Path

import numpy as np
from scipy.optimize import brentq, linprog
from scipy.special import betaln


def beta_mixture_confidence_sequence(n, successes, alpha, prior_a=0.5, prior_b=0.5):
    """Return a time-uniform beta-mixture CS for one Bernoulli mean.

    The mixture likelihood ratio is
        B(S+a, n-S+b) / B(a,b) / [p^S (1-p)^(n-S)].
    Inverting its Ville threshold 1/alpha gives simultaneous coverage over n.
    """
    n = int(n)
    successes = int(successes)
    if n < 0 or not 0 <= successes <= n:
        raise ValueError("Require n >= 0 and 0 <= successes <= n.")
    if not 0 < alpha < 1:
        raise ValueError("alpha must lie in (0, 1).")
    if prior_a <= 0 or prior_b <= 0:
        raise ValueError("Beta prior parameters must be positive.")
    if n == 0:
        return 0.0, 1.0

    log_threshold = math.log(1.0 / alpha)
    log_constant = float(
        betaln(successes + prior_a, n - successes + prior_b)
        - betaln(prior_a, prior_b)
    )

    def log_mixture_lr(p):
        if p <= 0.0:
            return math.inf if successes > 0 else log_constant
        if p >= 1.0:
            return math.inf if successes < n else log_constant
        return (
            log_constant
            - successes * math.log(p)
            - (n - successes) * math.log1p(-p)
        )

    phat = successes / n
    if log_mixture_lr(phat) > log_threshold:
        return None

    if successes == 0:
        lower = 0.0
    else:
        lower = brentq(
            lambda p: log_mixture_lr(p) - log_threshold,
            0.0,
            phat,
            xtol=1e-14,
        )

    if successes == n:
        upper = 1.0
    else:
        upper = brentq(
            lambda p: log_mixture_lr(p) - log_threshold,
            phat,
            1.0,
            xtol=1e-14,
        )
    return float(lower), float(upper)


def projected_prevalence_bounds(intervals, pi_minus_max, pi_plus_min):
    """Project three Bernoulli confidence intervals through the latent model.

    Variables are (a, t, q, pi_minus, pi_plus), where a=f/kappa and
    t=1/kappa. The model constraints become linear.
    """
    if len(intervals) != 3:
        raise ValueError("Provide intervals in order (target, negative, positive).")
    for interval in intervals:
        if interval is None or len(interval) != 2:
            return {"feasible": False, "reason": "At least one stream CS is empty."}
        lower, upper = interval
        if not 0 <= lower <= upper <= 1:
            return {"feasible": False, "reason": "At least one stream CS is invalid."}
    if not 0 <= pi_minus_max < pi_plus_min <= 1:
        raise ValueError("Require 0 <= pi_minus_max < pi_plus_min <= 1.")

    A_ub = []
    b_ub = []
    for (lower, upper), index in zip(intervals, (2, 3, 4)):
        row = np.zeros(5)
        row[0], row[1], row[index] = -1.0, lower, -1.0
        A_ub.append(row)
        b_ub.append(0.0)

        row = np.zeros(5)
        row[0], row[1], row[index] = 1.0, -upper, 1.0
        A_ub.append(row)
        b_ub.append(0.0)

    row = np.zeros(5)
    row[0], row[1] = 1.0, -1.0
    A_ub.append(row)
    b_ub.append(-1.0)

    bounds = [
        (0.0, None),
        (1.0, None),
        (0.0, 1.0),
        (0.0, pi_minus_max),
        (pi_plus_min, 1.0),
    ]
    A_ub = np.asarray(A_ub)
    b_ub = np.asarray(b_ub)

    lower_lp = linprog(
        np.array([0.0, 0.0, 1.0, 0.0, 0.0]),
        A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs"
    )
    upper_lp = linprog(
        np.array([0.0, 0.0, -1.0, 0.0, 0.0]),
        A_ub=A_ub, b_ub=b_ub, bounds=bounds, method="highs"
    )
    if not lower_lp.success or not upper_lp.success:
        return {
            "feasible": False,
            "reason": "The confidence region and maintained latent model do not intersect.",
        }

    def decode(x):
        a, t, q, pi_minus, pi_plus = map(float, x)
        kappa = 1.0 / t
        return {
            "q": q,
            "pi_minus": pi_minus,
            "pi_plus": pi_plus,
            "f": a / t,
            "s": (a + 1.0) / t,
            "kappa": kappa,
        }

    return {
        "feasible": True,
        "q_lower": float(lower_lp.fun),
        "q_upper": float(-upper_lp.fun),
        "lower_witness": decode(lower_lp.x),
        "upper_witness": decode(upper_lp.x),
    }


def analyze_counts(counts, alpha, pi_minus_max, pi_plus_min, q0=None):
    if len(counts) != 3:
        raise ValueError("Counts must be [(n_T,S_T),(n_-,S_-),(n_+,S_+)].")
    alpha_each = alpha / 3.0
    intervals = [
        beta_mixture_confidence_sequence(n, s, alpha_each)
        for n, s in counts
    ]
    result = projected_prevalence_bounds(intervals, pi_minus_max, pi_plus_min)
    result["counts"] = [
        {"n": int(n), "successes": int(s)} for n, s in counts
    ]
    result["stream_confidence_intervals"] = intervals
    result["alpha_total"] = alpha
    result["alpha_each"] = alpha_each
    if q0 is not None:
        result["q0"] = q0
        result["safe_certificate"] = bool(
            result.get("feasible", False) and result["q_upper"] < q0
        )
    return result


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--output", default="")
    args = parser.parse_args()

    n = 20000
    probs = (0.34, 0.14, 0.82)
    counts = [(n, round(n * p)) for p in probs]
    results = {
        "status": (
            "finite-sample anytime-valid confidence projection; synthetic iid Bernoulli "
            "illustration only; no BOF validation or optimal-cost theorem"
        ),
        "model": {
            "shared_channel": True,
            "pi_minus_interval": [0.0, 0.10],
            "pi_plus_interval": [0.85, 1.0],
            "sampling": "three independent iid Bernoulli streams; adaptive predictable sampling allowed",
        },
        "population_identified_set": {
            "q_lower": 0.25,
            "q_upper": 0.36470588235294116,
        },
        "q0_0_40": analyze_counts(counts, 0.05, 0.10, 0.85, q0=0.40),
        "q0_0_35": analyze_counts(counts, 0.05, 0.10, 0.85, q0=0.35),
    }
    output = json.dumps(results, indent=2)
    print(output)
    if args.output:
        path = Path(args.output)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(output + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
