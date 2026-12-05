#!/usr/bin/env python3
"""Stage 14: continuous-action strong duality, threshold solution, and matched baselines.

Requires numpy/scipy. All experiments are synthetic and do not validate BOF data.
Run:
  python scripts/stage14_continuous_duality_and_comparison.py
  python scripts/stage14_continuous_duality_and_comparison.py --quick
"""
import argparse
import json
import math
import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq, linprog


def kl(a, b):
    a = np.clip(np.asarray(a, dtype=float), 1e-12, 1 - 1e-12)
    b = np.clip(np.asarray(b, dtype=float), 1e-12, 1 - 1e-12)
    return np.maximum(a * np.log(a / b) + (1 - a) * np.log((1 - a) / (1 - b)), 0.0)


def finite_toy():
    p = np.array([0.8, 0.2])
    eta = np.array([0.1, 0.9])
    f, s = 0.1, 0.9
    h = f + (s - f) * eta
    alternatives = {
        "Q2": (0.1, 0.83, (h - 0.1) / (0.83 - 0.1)),
        "Q3": (0.05, 0.9, (h - 0.05) / (0.9 - 0.05)),
        "Q4": (0.1, 0.9, np.array([0.2, 0.9])),
    }
    qmax = 0.275
    info = {}
    for name, (ff, ss, ee) in alternatives.items():
        hh = ff + (ss - ff) * ee
        info[name] = {
            "q": float(p @ ee),
            "target_kl": [float(v) for v in kl(h, hh)],
            "negative_anchor_kl": float(kl(f, ff)),
            "positive_anchor_kl": float(kl(s, ss)),
        }
        assert info[name]["q"] > qmax

    c0 = 0.2
    cg = np.array([0.5, 2.0])
    names = ["Q2", "Q3", "Q4"]
    # Variables: x, nu_1, nu_2, z_minus, z_plus.
    c = np.r_[c0, cg, 1.0, 1.0]
    A, b = [], []
    for name in names:
        row = [0.0]
        row.extend([-v for v in info[name]["target_kl"]])
        row.extend([-info[name]["negative_anchor_kl"],
                    -info[name]["positive_anchor_kl"]])
        A.append(row)
        b.append(-1.0)
    for i in range(2):
        row = np.zeros(5)
        row[0] = -p[i]
        row[1 + i] = 1.0
        A.append(row)
        b.append(0.0)
    primal = linprog(c, A_ub=np.asarray(A), b_ub=np.asarray(b),
                     bounds=[(0, None)] * 5, method="highs")
    if not primal.success:
        raise RuntimeError(primal.message)
    dual_value = float(np.asarray(b) @ primal.ineqlin.marginals)
    mu = (-primal.ineqlin.marginals[:3]).tolist()
    x, nu1, nu2, zm, zp = primal.x

    # Equivalent finite-action design: deterministic audit subsets of two strata
    # plus the two anchor actions. Randomized policies are mixtures of these extremes.
    policies = [(0, 0), (0, 1), (1, 0), (1, 1)]
    action_costs, action_infos = [], []
    for r1, r2 in policies:
        action_costs.append(c0 + p[0] * cg[0] * r1 + p[1] * cg[1] * r2)
        action_infos.append([
            p[0] * r1 * info[nm]["target_kl"][0]
            + p[1] * r2 * info[nm]["target_kl"][1]
            for nm in names
        ])
    Aa, ba = [], []
    for j, nm in enumerate(names):
        Aa.append([-action_infos[i][j] for i in range(4)] +
                  [-info[nm]["negative_anchor_kl"],
                   -info[nm]["positive_anchor_kl"]])
        ba.append(-1.0)
    finite_action = linprog(np.asarray(action_costs + [1.0, 1.0]),
                            A_ub=np.asarray(Aa), b_ub=np.asarray(ba),
                            bounds=[(0, None)] * 6, method="highs")
    if not finite_action.success:
        raise RuntimeError(finite_action.message)

    # Full target-reference audit and 50% random audit comparators, both retaining anchors.
    zminus = 1.0 / info["Q3"]["negative_anchor_kl"]
    zplus = 1.0 / info["Q2"]["positive_anchor_kl"]
    anchor_cost = zminus + zplus
    kq4 = info["Q4"]["target_kl"][0]
    x_full = 1.0 / (p[0] * kq4)
    full_cost = x_full * (c0 + p @ cg) + anchor_cost
    random_rate = 0.5
    x_random = 1.0 / (p[0] * random_rate * kq4)
    random_cost = x_random * (c0 + random_rate * (p @ cg)) + anchor_cost

    mu_arr = np.asarray(mu)
    K_mu = np.zeros(2)
    for j, nm in enumerate(names):
        K_mu += mu_arr[j] * np.asarray(info[nm]["target_kl"])
    lambda_x = np.maximum(K_mu - cg, 0.0)
    dual_base_use = float(p @ lambda_x)
    dual_negative_use = float(mu_arr @ np.array([info[nm]["negative_anchor_kl"] for nm in names]))
    dual_positive_use = float(mu_arr @ np.array([info[nm]["positive_anchor_kl"] for nm in names]))

    return {
        "qmax": qmax,
        "true_q": float(p @ eta),
        "alternatives": info,
        "primal": {"cost": float(primal.fun), "dual_value": dual_value,
                   "duality_gap": float(primal.fun - dual_value),
                   "x": float(x), "nu": [float(nu1), float(nu2)],
                   "z_minus": float(zm), "z_plus": float(zp)},
        "dual": {"least_favourable_masses_Q2_Q3_Q4": mu,
                 "lambda_by_stratum": lambda_x.tolist(),
                 "base_budget_used": dual_base_use,
                 "negative_anchor_budget_used": dual_negative_use,
                 "positive_anchor_budget_used": dual_positive_use,
                 "dual_mass": float(sum(mu))},
        "finite_action_equivalence": {
            "policies_r1_r2": policies,
            "action_costs": [float(v) for v in action_costs],
            "optimal_cost": float(finite_action.fun),
            "optimal_policy_counts": finite_action.x.tolist(),
            "gap_vs_nested_LP": float(finite_action.fun - primal.fun)},
        "benchmarks": {"anchor_cost": float(anchor_cost),
                       "full_target_audit_cost": float(full_cost),
                       "random_50pct_target_audit_cost": float(random_cost),
                       "selective_saving_vs_full": float(1 - primal.fun / full_cost),
                       "selective_saving_vs_random50": float(1 - primal.fun / random_cost),
                       "no_anchor_cost": "infinite: Q2/Q3 observationally equivalent on target stream",
                       "anchor_only_cost": "infinite: Q4 changes target conditional law"}
    }


def continuous_exact():
    f, s, c0 = 0.1, 0.9, 0.2
    q_true, qmax = 0.42, 0.425
    def eta(x): return 0.08 + 0.68 * x
    def h(x): return f + (s - f) * eta(x)
    def cg(x): return 0.5 + 1.5 * x
    def kt(x): return float(kl(h(x), h(x) + 0.128 * 0.2 * x))

    f_minus = f - 0.1 * 0.3
    s_plus = s - 0.2 * 0.3
    kminus = float(kl(f, f_minus))
    kplus = float(kl(s, s_plus))
    rho = brentq(lambda v: quad(lambda x: max(kt(x) - v * cg(x), 0.0),
                                0.0, 1.0, epsabs=1e-13)[0] - v * c0,
                 1e-12, 1.0, xtol=1e-14)
    cut = brentq(lambda x: kt(x) - rho * cg(x), 0.1, 1.0)
    target_cost = 1.0 / rho
    x_count = 1.0 / quad(kt, cut, 1.0, epsabs=1e-13)[0]
    nu_mass = x_count * (1.0 - cut)
    target_cost_rebuilt = x_count * (c0 + quad(cg, cut, 1.0)[0])
    zminus, zplus = 1.0 / kminus, 1.0 / kplus
    total = target_cost + zminus + zplus

    q_minus, q_plus = [], []
    for t in [0.3, 0.5]:
        ft, st = f - 0.1 * t, s
        q_minus.append(quad(lambda x: (h(x) - ft) / (st - ft), 0, 1)[0])
        ft, st = f, s - 0.2 * t
        q_plus.append(quad(lambda x: (h(x) - ft) / (st - ft), 0, 1)[0])
    q_target = [q_true + 0.08 * u for u in [0.2, 1.0]]

    return {"true_q": q_true, "qmax": qmax,
            "unsafe_q_ranges_endpoint_values": {
                "negative_anchor_branch": q_minus,
                "positive_anchor_branch": q_plus,
                "target_audit_branch": q_target},
            "least_favourable_anchor_kl": {"negative": kminus, "positive": kplus},
            "target_rate_rho": rho, "target_cost_coefficient": target_cost,
            "optimal_threshold_x": cut, "target_units_per_log_threshold": x_count,
            "verified_units_per_log_threshold": nu_mass,
            "target_cost_reconstructed": target_cost_rebuilt,
            "negative_anchor_units_per_log_threshold": zminus,
            "positive_anchor_units_per_log_threshold": zplus,
            "total_cost_coefficient": total,
            "optimal_policy": "verify G iff x exceeds the unique threshold x*",
            "dual_target_mass": target_cost,
            "dual_base_budget_check": float(quad(lambda x: max(target_cost * kt(x) - cg(x), 0.0), 0, 1)[0]),
            "dual_base_budget": c0}


def continuous_discretization(K_values=(10, 20, 40, 80)):
    rows = []
    for K in K_values:
        xg = (np.arange(K) + 0.5) / K
        p = np.ones(K) / K
        eta = 0.08 + 0.68 * xg
        f, s = 0.1, 0.9
        h = f + (s - f) * eta
        cg = 0.5 + 1.5 * xg
        fm, sm = f - 0.1 * 0.3, s
        km = float(kl(f, fm))
        fp, sp = f, s - 0.2 * 0.3
        kp = float(kl(s, sp))
        ht = h + 0.128 * 0.2 * xg
        kt = kl(h, ht)
        nvar = K + 3
        c = np.r_[0.2, cg, 1.0, 1.0]
        A, b = [], []
        A.append(np.r_[0.0, np.zeros(K), -km, 0.0]); b.append(-1.0)
        A.append(np.r_[0.0, np.zeros(K), 0.0, -kp]); b.append(-1.0)
        A.append(np.r_[0.0, -kt, 0.0, 0.0]); b.append(-1.0)
        for i, pi in enumerate(p):
            row = np.zeros(nvar); row[0] = -pi; row[1 + i] = 1.0
            A.append(row); b.append(0.0)
        fit = linprog(c, A_ub=np.asarray(A), b_ub=np.asarray(b),
                      bounds=[(0, None)] * nvar, method="highs")
        if not fit.success:
            raise RuntimeError(fit.message)
        dual = float(np.asarray(b) @ fit.ineqlin.marginals)
        nu = fit.x[1:1 + K]
        density = nu / (p * fit.x[0])
        active = np.where(density > 0.5)[0]
        rows.append({"bins": K, "primal_cost": float(fit.fun),
                     "dual_cost": dual, "duality_gap": float(fit.fun - dual),
                     "target_units": float(fit.x[0]),
                     "verified_units": float(nu.sum()),
                     "negative_anchor_units": float(fit.x[-2]),
                     "positive_anchor_units": float(fit.x[-1]),
                     "first_verified_bin_center": float(xg[active[0]]) if active.size else None,
                     "last_unverified_bin_center": float(xg[active[0] - 1]) if active.size and active[0] else None})
    return rows


def high_power_sim(reps=30000, seed=20261216):
    # Oracle design simulation only; the theorem separately adds an independent o(L)-cost pilot.
    p1, h1, hq4 = 0.8, 0.18, 0.26
    f, f_q3 = 0.1, 0.05
    s, s_q2 = 0.9, 0.83
    x0, zminus, zplus = 69.49870785131054, 48.41625840340383, 50.48126012998859
    rng = np.random.default_rng(seed)
    out = []
    for L in [10, 20, 40, 80, 160, 320, 640]:
        delta = L ** (-0.25)
        scale = L * (1.0 + delta)
        nt = int(math.ceil(x0 * scale))
        nm = int(math.ceil(zminus * scale))
        np_ = int(math.ceil(zplus * scale))
        nrep = reps if L <= 80 else max(10000, reps // 2)
        nv = rng.binomial(nt, p1, size=nrep)
        kg = rng.binomial(nv, h1)
        km = rng.binomial(nm, f, size=nrep)
        kp = rng.binomial(np_, s, size=nrep)
        lr_target = kg * np.log(h1 / hq4) + (nv - kg) * np.log((1 - h1) / (1 - hq4))
        lr_minus = km * np.log(f / f_q3) + (nm - km) * np.log((1 - f) / (1 - f_q3))
        lr_plus = kp * np.log(s / s_q2) + (np_ - kp) * np.log((1 - s) / (1 - s_q2))
        log_e = np.minimum(np.minimum(lr_target, lr_minus), lr_plus)
        hit = int(np.sum(log_e >= L))
        phat = hit / nrep
        z = 1.959963984540054
        den = 1 + z * z / nrep
        mid = (phat + z * z / (2 * nrep)) / den
        half = z * math.sqrt(phat * (1 - phat) / nrep + z * z / (4 * nrep * nrep)) / den
        cost = nt * (0.2 + p1 * 0.5) + nm + np_
        out.append({"log_alpha_inverse": L, "slack": delta,
                    "replications": nrep, "power": phat,
                    "wilson95": [mid - half, mid + half],
                    "cost_per_log_threshold": cost / L})
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--quick", action="store_true")
    ap.add_argument("--output", default="")
    args = ap.parse_args()
    K_values = (10, 20) if args.quick else (10, 20, 40, 80)
    reps = 5000 if args.quick else 30000
    result = {
        "status": "conditional theory and synthetic numerical checks; no BOF validation",
        "finite_action_matched_comparison": finite_toy(),
        "continuous_exact_threshold_solution": continuous_exact(),
        "continuous_X_discretization": continuous_discretization(K_values),
        "oracle_high_power_scaling": high_power_sim(reps=reps)
    }
    out = json.dumps(result, indent=2)
    print(out)
    if args.output:
        from pathlib import Path
        path = Path(args.output)
        path.parent.mkdir(parents=True, exist_ok=True)
        path.write_text(out + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
