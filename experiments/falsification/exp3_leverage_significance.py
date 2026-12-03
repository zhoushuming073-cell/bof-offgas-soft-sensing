"""Experiment 3: Leave-Leverage-Heat-Out Retraining & Paired Statistical Significance.

Tests whether `prior_fpcr`'s advantage on CO2 is driven solely by leverage heats `6C02057`
(5 s feedback) or `6C02058` (Open-Loop):
1. Complete from-scratch Subset Nested LOHO retraining (excluding target heat(s) from ALL
   outer/inner training, lead estimation, fPCA bases, standardization, and CV selection):
   - Full_10: All 10 heats.
   - Subset_A_no_6C02057: 9 heats excluding `6C02057`.
   - Subset_B_no_6C02058: 9 heats excluding `6C02058`.
   - Subset_C_no_57_58: 8 heats excluding both `6C02057` and `6C02058`.
2. Paired Heat-Level Statistical Tests (`seed = 20261202`, `B = 10,000` paired heat-bootstrap):
   - Exact two-sided Wilcoxon signed-rank p-value on per-heat Delta R^2_h.
   - Win / Tie / Loss counts.
   - 10,000-replicate paired heat-bootstrap mean difference and 95% percentile CI.
"""
from __future__ import annotations

from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.stats import wilcoxon
from threadpoolctl import threadpool_limits

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from experiments.falsification.common_h1 import (  # noqa: E402
    GAINS,
    HEATS,
    H1Evaluator,
    RESULTS_DIR,
    SEED,
    SYM_ALPHAS,
    SYM_STRENGTHS,
    build_h1_data_map,
    feedback_h1,
    grid_h1,
    is_in_orig_pool,
    load_raw_and_cache_arrays,
    make_fixed_lead_fn,
    make_train_median_lead_fn,
    model_family,
    replay_feedback_h1,
    score_predictions,
)

POSITIVE_STEPS = (5.0, 15.0)
ALL_STEPS = (0.0, 5.0, 15.0)
N_BOOTSTRAP = 10_000

SUBSETS = (
    ("Full_10", HEATS),
    ("Subset_A_no_6C02057", tuple(h for h in HEATS if h != "6C02057")),
    ("Subset_B_no_6C02058", tuple(h for h in HEATS if h != "6C02058")),
    ("Subset_C_no_57_58", tuple(h for h in HEATS if h not in ("6C02057", "6C02058"))),
)


def _eval_subset_loho(
    full_data_map: dict[str, dict],
    subset_name: str,
    subset_heats: tuple[str, ...],
    setting_name: str,
    lead_fn,
) -> list[dict]:
    """Retrain complete Nested LOHO strictly within `subset_heats` (zero access to excluded heats)."""
    sub_map = {h: full_data_map[h] for h in subset_heats}
    ev = H1Evaluator(sub_map, lead_fn)
    rows = []

    for h in subset_heats:
        tr = tuple(j for j in subset_heats if j != h)
        assert set(tr).issubset(set(subset_heats)) and h not in tr
        for g in (0, 1):
            gas_name = ("CO2", "CO")[g]

            inner_sym = []
            names_sym = None
            for j in tr:
                sub = tuple(k for k in tr if k != j)
                ps_j, d_j = ev.candidates_sym(sub, j, g, alphas=SYM_ALPHAS, strengths=SYM_STRENGTHS)
                names_sym = sorted(ps_j)
                v_j = np.stack([ps_j[n] for n in names_sym])
                y_j = sub_map[j]["y"][sub_map[j]["idx"], g]
                inner_sym.append(np.stack([grid_h1(v_j, y_j, d_j, s, sub_map[j]["dt"]) for s in POSITIVE_STEPS]))
            scores_sym = np.mean(inner_sym, axis=0)
            ps_sym, d_outer = ev.candidates_sym(tr, h, g, alphas=SYM_ALPHAS, strengths=SYM_STRENGTHS)
            assert names_sym == sorted(ps_sym)

            y = sub_map[h]["y"][sub_map[h]["idx"], g]
            dt = sub_map[h]["dt"]

            specs = [
                ("prior_fpcr", np.array([names_sym.index("prior_fpcr")])),
                (
                    "fusion_orig",
                    np.array([i for i, n in enumerate(names_sym) if model_family(n) == "fusion" and is_in_orig_pool(n, g)]),
                ),
                (
                    "fusion_sym",
                    np.array([i for i, n in enumerate(names_sym) if model_family(n) == "fusion"]),
                ),
                ("inner_cv_selected", np.arange(len(names_sym))),
            ]

            for comp, ids in specs:
                base_idx = int(ids[int(np.argmax(scores_sym[0, ids, 0]))])
                for step in ALL_STEPS:
                    if step == 0.0:
                        b = base_idx
                        gain = 0.0
                        inn = float(scores_sym[0, b, 0])
                        vv = ps_sym[names_sym[b]].copy()
                    else:
                        si = POSITIVE_STEPS.index(step)
                        r = scores_sym[si, ids, :]
                        ii, jj = np.unravel_index(int(np.argmax(r)), r.shape)
                        b = int(ids[ii])
                        gain = float(GAINS[jj])
                        inn = float(r[ii, jj])
                        vv, _ = feedback_h1(ps_sym[names_sym[b]], y, d_outer, step, gain, dt)
                        chk = replay_feedback_h1(ps_sym[names_sym[b]], y, d_outer, step, gain, dt)
                        assert float(np.max(np.abs(chk - vv))) < 1e-10

                    rows.append({
                        "setting": setting_name,
                        "subset": subset_name,
                        "n_heats": len(subset_heats),
                        "heat": h,
                        "gas": gas_name,
                        "interval_s": float(step),
                        "comparator": comp,
                        "model": names_sym[b],
                        "gain": gain,
                        "lead_s": int(d_outer),
                        "inner_r2": inn,
                        "n": int(len(y)),
                        **score_predictions(y, vv),
                    })
    return rows


def compute_paired_stats(
    delta_r2: np.ndarray,
    delta_rmse: np.ndarray,
    seed: int = SEED,
    n_boot: int = N_BOOTSTRAP,
) -> dict:
    """Compute exact two-sided Wilcoxon signed-rank p-value, win/loss counts, and 10k paired bootstrap CI."""
    n = len(delta_r2)
    wins = int(np.sum(delta_r2 > 1e-12))
    losses = int(np.sum(delta_r2 < -1e-12))
    ties = int(n - wins - losses)

    nz = delta_r2[np.abs(delta_r2) > 1e-12]
    if len(nz) == 0:
        wilcox_stat, wilcox_p = 0.0, 1.0
    else:
        res = wilcoxon(nz, alternative="two-sided", method="exact")
        wilcox_stat, wilcox_p = float(res.statistic), float(res.pvalue)

    rng = np.random.default_rng(seed)
    boot_idx = rng.integers(0, n, size=(n_boot, n))
    boot_r2_means = delta_r2[boot_idx].mean(axis=1)
    boot_rmse_means = delta_rmse[boot_idx].mean(axis=1)

    ci_lo, ci_hi = float(np.percentile(boot_r2_means, 2.5)), float(np.percentile(boot_r2_means, 97.5))
    rmse_ci_lo, rmse_ci_hi = float(np.percentile(boot_rmse_means, 2.5)), float(np.percentile(boot_rmse_means, 97.5))

    return {
        "n_heats": n,
        "wins": wins,
        "ties": ties,
        "losses": losses,
        "win_loss_str": f"{wins}W-{ties}T-{losses}L" if ties else f"{wins}W-{losses}L",
        "mean_delta_r2": float(delta_r2.mean()),
        "median_delta_r2": float(np.median(delta_r2)),
        "boot_mean_delta_r2": float(boot_r2_means.mean()),
        "boot_ci95_r2_lo": ci_lo,
        "boot_ci95_r2_hi": ci_hi,
        "ci95_crosses_zero": bool(ci_lo <= 0.0 <= ci_hi),
        "wilcoxon_stat": wilcox_stat,
        "wilcoxon_p_two_sided": wilcox_p,
        "mean_delta_rmse": float(delta_rmse.mean()),
        "boot_ci95_rmse_lo": rmse_ci_lo,
        "boot_ci95_rmse_hi": rmse_ci_hi,
    }


def run_exp3(raw_bundle: dict[str, dict] | None = None) -> dict:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    with threadpool_limits(limits=1):
        if raw_bundle is None:
            raw_bundle = load_raw_and_cache_arrays(include_physics=False)
        data_map = build_h1_data_map(raw_bundle, pref_mode="full", include_physics=False)

        settings = [
            ("A_dg_90s", make_train_median_lead_fn()),
            ("B_fixed_30s", make_fixed_lead_fn(30)),
        ]

        fold_rows = []
        for s_name, l_fn in settings:
            for sub_name, sub_heats in SUBSETS:
                print(f"[Exp 3] Retraining Nested LOHO from scratch: {s_name} | {sub_name} ({len(sub_heats)} heats) ...", flush=True)
                fold_rows.extend(_eval_subset_loho(data_map, sub_name, sub_heats, s_name, l_fn))

        df_folds = pd.DataFrame(fold_rows)
        summary = (
            df_folds.groupby(["setting", "subset", "n_heats", "gas", "interval_s", "comparator"], as_index=False)
            .agg(
                macro_r2=("r2", "mean"),
                macro_rmse=("rmse", "mean"),
                macro_mae=("mae", "mean"),
                median_r2=("r2", "median"),
                worst_r2=("r2", "min"),
                total_points=("n", "sum"),
            )
        )

        # Paired statistical significance tests
        sig_rows = []
        for s_name, _ in settings:
            for sub_name, sub_heats in SUBSETS:
                for gas_name in ("CO2", "CO"):
                    for step in ALL_STEPS:
                        sub_df = df_folds[
                            (df_folds.setting == s_name)
                            & (df_folds.subset == sub_name)
                            & (df_folds.gas == gas_name)
                            & (df_folds.interval_s == step)
                        ]
                        p_df = sub_df[sub_df.comparator == "prior_fpcr"].sort_values("heat").reset_index(drop=True)
                        assert tuple(p_df["heat"]) == sub_heats

                        for ref_comp in ("fusion_orig", "fusion_sym"):
                            f_df = sub_df[sub_df.comparator == ref_comp].sort_values("heat").reset_index(drop=True)
                            assert tuple(f_df["heat"]) == sub_heats
                            d_r2 = p_df["r2"].to_numpy() - f_df["r2"].to_numpy()
                            d_rmse = p_df["rmse"].to_numpy() - f_df["rmse"].to_numpy()
                            st = compute_paired_stats(d_r2, d_rmse, seed=SEED, n_boot=N_BOOTSTRAP)
                            sig_rows.append({
                                "setting": s_name,
                                "subset": sub_name,
                                "gas": gas_name,
                                "interval_s": step,
                                "comparison": f"prior_fpcr_vs_{ref_comp}",
                                "prior_macro_r2": float(p_df["r2"].mean()),
                                "ref_macro_r2": float(f_df["r2"].mean()),
                                "prior_macro_rmse": float(p_df["rmse"].mean()),
                                "ref_macro_rmse": float(f_df["rmse"].mean()),
                                **st,
                            })

        df_sig = pd.DataFrame(sig_rows)
        df_folds.to_csv(RESULTS_DIR / "exp3_subset_folds.csv", index=False)
        summary.to_csv(RESULTS_DIR / "exp3_subset_summary.csv", index=False)
        df_sig.to_csv(RESULTS_DIR / "exp3_paired_significance.csv", index=False)

        co2_sig = df_sig[(df_sig.setting == "A_dg_90s") & (df_sig.gas == "CO2") & (df_sig.interval_s.isin([0.0, 5.0]))]
        print("\n=== [Exp 3] CO2 Subset Retraining & Paired Significance (Setting A: d_g) ===", flush=True)
        print(
            co2_sig[[
                "subset", "interval_s", "comparison", "prior_macro_r2", "ref_macro_r2",
                "mean_delta_r2", "win_loss_str", "wilcoxon_p_two_sided",
                "boot_ci95_r2_lo", "boot_ci95_r2_hi", "ci95_crosses_zero",
            ]].to_string(index=False),
            flush=True,
        )

        return {
            "folds": df_folds,
            "summary": summary,
            "significance": df_sig,
        }


if __name__ == "__main__":
    run_exp3()
