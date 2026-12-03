"""Experiment 1: Symmetric Base Ablation (Fixing Asymmetric CO2 Base Restriction).

Tests whether `prior_fpcr` still beats `fusion` on CO2 once `fusion` and `fusion32` are
allowed to use `base in ('median', 'sim', 'fpcr')` symmetrically on both CO2 and CO, with
expanded shrinkage `strength in (0.1, 0.25, 0.5, 1.0)` and `alpha in (0.03, 0.3, 3.0, 30.0)`:
- Setting A: Train-fold 90 s median lead `d_g` (13-14 s), intervals {0, 5, 15} s.
- Setting B: Fixed industrial leads `d = 20 s` and `d = 30 s`, intervals {0, 5, 15} s.
"""
from __future__ import annotations

from pathlib import Path
import sys
import numpy as np
import pandas as pd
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
    SYM_ALPHAS,
    SYM_STRENGTHS,
    build_h1_data_map,
    feedback_h1,
    grid_h1,
    is_in_orig_pool,
    is_in_sym_origgrid_pool,
    load_raw_and_cache_arrays,
    make_fixed_lead_fn,
    make_train_median_lead_fn,
    model_family,
    replay_feedback_h1,
    run_truncated_prefix_checks,
    score_predictions,
)

POSITIVE_STEPS = (5.0, 15.0)
ALL_STEPS = (0.0, 5.0, 15.0)


def _select_and_eval(
    names: list[str],
    ids: np.ndarray,
    inner_scores: np.ndarray,
    outer_preds: dict[str, np.ndarray],
    y: np.ndarray,
    d: int,
    dt: float,
    comparator_label: str,
) -> list[dict]:
    """Select (model, gain) purely from inner_scores and score on outer held-out heat."""
    assert len(ids) > 0, f"Empty candidate group for {comparator_label}"
    base_idx = int(ids[int(np.argmax(inner_scores[0, ids, 0]))])
    out = []
    for step in ALL_STEPS:
        if step == 0.0:
            b = base_idx
            gain = 0.0
            inn = float(inner_scores[0, b, 0])
            vv = outer_preds[names[b]].copy()
            n_fb = 0
            replay_err = 0.0
        else:
            si = POSITIVE_STEPS.index(step)
            r = inner_scores[si, ids, :]
            ii, jj = np.unravel_index(int(np.argmax(r)), r.shape)
            b = int(ids[ii])
            gain = float(GAINS[jj])
            inn = float(r[ii, jj])
            vv, n_fb = feedback_h1(outer_preds[names[b]], y, d, step, gain, dt)
            chk = replay_feedback_h1(outer_preds[names[b]], y, d, step, gain, dt)
            replay_err = float(np.max(np.abs(chk - vv)))
            assert replay_err < 1e-10, f"Feedback replay mismatch: {replay_err}"

        sel_name = names[b]
        is_fusion_fpcr = ("_fpcr_" in sel_name) and sel_name.startswith("fusion")
        out.append({
            "comparator": comparator_label,
            "selected_family": model_family(sel_name),
            "interval_s": float(step),
            "model": sel_name,
            "uses_fpcr_base": bool(sel_name == "prior_fpcr" or is_fusion_fpcr),
            "is_prior_fpcr": bool(sel_name == "prior_fpcr"),
            "is_fusion_fpcr": bool(is_fusion_fpcr),
            "gain": gain,
            "lead_s": int(d),
            "inner_r2": inn,
            "n": int(len(y)),
            "n_with_feedback": int(n_fb),
            "replay_max_err": replay_err,
            **score_predictions(y, vv),
        })
    return out


def evaluate_setting(data_map: dict[str, dict], setting_name: str, lead_fn) -> list[dict]:
    """Run complete 10-heat Nested LOHO for one lead setting across all comparators."""
    ev = H1Evaluator(data_map, lead_fn)
    rows = []

    for h in HEATS:
        tr = tuple(j for j in HEATS if j != h)
        for g in (0, 1):
            gas_name = ("CO2", "CO")[g]

            # Evaluate full symmetric superset once; orig and sym_origgrid are exact index subsets!
            inner_sym = []
            names_sym = None
            for j in tr:
                sub = tuple(k for k in tr if k != j)
                ps_j, d_j = ev.candidates_sym(sub, j, g, alphas=SYM_ALPHAS, strengths=SYM_STRENGTHS)
                names_sym = sorted(ps_j)
                v_j = np.stack([ps_j[n] for n in names_sym])
                y_j = data_map[j]["y"][data_map[j]["idx"], g]
                inner_sym.append(np.stack([grid_h1(v_j, y_j, d_j, s, data_map[j]["dt"]) for s in POSITIVE_STEPS]))
            scores_sym = np.mean(inner_sym, axis=0)
            ps_sym, d_outer = ev.candidates_sym(tr, h, g, alphas=SYM_ALPHAS, strengths=SYM_STRENGTHS)
            assert names_sym == sorted(ps_sym)

            y = data_map[h]["y"][data_map[h]["idx"], g]
            dt = data_map[h]["dt"]

            eval_specs = [
                ("prior_fpcr", np.array([names_sym.index("prior_fpcr")])),
                (
                    "prior_orig",
                    np.array([i for i, n in enumerate(names_sym) if model_family(n) == "prior" and is_in_orig_pool(n, g)]),
                ),
                (
                    "fusion_orig",
                    np.array([i for i, n in enumerate(names_sym) if model_family(n) == "fusion" and is_in_orig_pool(n, g)]),
                ),
                (
                    "fusion_sym_origgrid",
                    np.array([i for i, n in enumerate(names_sym) if model_family(n) == "fusion" and is_in_sym_origgrid_pool(n)]),
                ),
                (
                    "fusion_sym",
                    np.array([i for i, n in enumerate(names_sym) if model_family(n) == "fusion"]),
                ),
                ("inner_cv_selected", np.arange(len(names_sym))),
            ]
            for comp_name, idx_arr in eval_specs:
                for rec in _select_and_eval(names_sym, idx_arr, scores_sym, ps_sym, y, d_outer, dt, comp_name):
                    rows.append({"setting": setting_name, "heat": h, "gas": gas_name, **rec})

    return rows


def verify_against_archived_baseline(df_folds: pd.DataFrame) -> float:
    """Assert exact agreement (< 1e-12) between our Setting A fusion_orig/prior_orig and archived H1."""
    archived_path = REPO_ROOT / "baseline" / "archived_results" / "integrated_90_H1" / "fold_metrics.csv"
    arch = pd.read_csv(archived_path)
    max_diff = 0.0
    for fam, comp in [("fusion", "fusion_orig"), ("prior", "prior_orig")]:
        a_sub = arch[arch.family == fam].sort_values(["heat", "gas", "interval_s"]).reset_index(drop=True)
        b_sub = (
            df_folds[(df_folds.setting == "A_dg_90s") & (df_folds.comparator == comp)]
            .sort_values(["heat", "gas", "interval_s"])
            .reset_index(drop=True)
        )
        assert len(a_sub) == len(b_sub) == 60
        for col in ("r2", "rmse", "mae"):
            diff = float(np.max(np.abs(a_sub[col].to_numpy() - b_sub[col].to_numpy())))
            max_diff = max(max_diff, diff)
    assert max_diff < 1e-12, f"Baseline reproduction drift detected: {max_diff}"
    return max_diff


def run_exp1(raw_bundle: dict[str, dict] | None = None) -> dict:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    with threadpool_limits(limits=1):
        if raw_bundle is None:
            raw_bundle = load_raw_and_cache_arrays(include_physics=False)
        data_map = build_h1_data_map(raw_bundle, pref_mode="full", include_physics=False)

        settings = [
            ("A_dg_90s", make_train_median_lead_fn()),
            ("B_fixed_20s", make_fixed_lead_fn(20)),
            ("B_fixed_30s", make_fixed_lead_fn(30)),
        ]

        all_rows = []
        for s_name, l_fn in settings:
            print(f"[Exp 1] Running 10-heat Nested LOHO for {s_name} ...", flush=True)
            all_rows.extend(evaluate_setting(data_map, s_name, l_fn))

        df_folds = pd.DataFrame(all_rows)
        baseline_diff = verify_against_archived_baseline(df_folds)
        print(f"[Exp 1] Verified exact match to archived integrated_90_H1 (max diff = {baseline_diff:.3e})", flush=True)

        # Truncated-prefix consistency audit across symmetric candidate pool (25 checks: 5 heats x 5 cuts x 2 gases = 50 checks!)
        prefix_rows = run_truncated_prefix_checks(
            raw_bundle,
            make_train_median_lead_fn(),
            heats_to_test=("6B03205", "6B03270", "6C02057", "6C02058", "6C02108"),
            include_physics=False,
            pref_mode="full",
            experiment_tag="exp1_candidates_sym",
        )
        prefix_max = max(r["max_abs_diff"] for r in prefix_rows)
        assert len(prefix_rows) >= 30 and prefix_max < 1e-10
        print(f"[Exp 1] Truncated-prefix checks passed: {len(prefix_rows)} re-executions, max diff = {prefix_max:.3e}", flush=True)

        summary = (
            df_folds.groupby(["setting", "gas", "interval_s", "comparator"], as_index=False)
            .agg(
                macro_r2=("r2", "mean"),
                macro_rmse=("rmse", "mean"),
                macro_mae=("mae", "mean"),
                median_r2=("r2", "median"),
                worst_r2=("r2", "min"),
                heats=("heat", "nunique"),
                total_points=("n", "sum"),
                prior_fpcr_folds=("is_prior_fpcr", "sum"),
                fusion_fpcr_folds=("is_fusion_fpcr", "sum"),
            )
        )
        assert (summary["heats"] == 10).all() and (summary["total_points"] == 12449).all()
        summary["prior_fpcr_ratio"] = summary["prior_fpcr_folds"] / summary["heats"]
        summary["fusion_fpcr_ratio"] = summary["fusion_fpcr_folds"] / summary["heats"]

        # Detailed selection breakdown for inner_cv_selected and fusion_sym
        sel_rows = []
        for (setting, gas, step, comp), grp in df_folds[
            df_folds.comparator.isin(["inner_cv_selected", "fusion_sym", "fusion_sym_origgrid"])
        ].groupby(["setting", "gas", "interval_s", "comparator"]):
            n_total = len(grp)
            n_prior_fpcr = int(grp["is_prior_fpcr"].sum())
            n_fusion_fpcr = int(grp["is_fusion_fpcr"].sum())
            n_prior_sim = int((grp["model"] == "prior_sim").sum())
            n_fusion_sim = int(grp["model"].str.contains("_sim_").sum())
            n_fusion_med = int(grp["model"].str.contains("_median_").sum())
            n_other = n_total - (n_prior_fpcr + n_fusion_fpcr + n_prior_sim + n_fusion_sim + n_fusion_med)
            sel_rows.append({
                "setting": setting,
                "gas": gas,
                "interval_s": step,
                "comparator": comp,
                "total_folds": n_total,
                "prior_fpcr_folds": n_prior_fpcr,
                "prior_fpcr_ratio": n_prior_fpcr / n_total,
                "fusion_fpcr_folds": n_fusion_fpcr,
                "fusion_fpcr_ratio": n_fusion_fpcr / n_total,
                "prior_sim_folds": n_prior_sim,
                "fusion_sim_folds": n_fusion_sim,
                "fusion_median_folds": n_fusion_med,
                "other_folds": n_other,
                "models_selected": "; ".join(f"{k}:{v}" for k, v in grp["model"].value_counts().items()),
            })
        df_sel = pd.DataFrame(sel_rows)

        df_folds.to_csv(RESULTS_DIR / "exp1_folds.csv", index=False)
        summary.to_csv(RESULTS_DIR / "exp1_summary.csv", index=False)
        df_sel.to_csv(RESULTS_DIR / "exp1_selection_counts.csv", index=False)
        pd.DataFrame(prefix_rows).to_csv(RESULTS_DIR / "exp1_prefix_checks.csv", index=False)

        co2_view = summary[
            (summary.gas == "CO2")
            & (summary.comparator.isin(["prior_fpcr", "fusion_orig", "fusion_sym_origgrid", "fusion_sym", "inner_cv_selected"]))
        ].sort_values(["setting", "interval_s", "comparator"])
        print("\n=== [Exp 1] CO2 Summary ===", flush=True)
        print(co2_view[["setting", "interval_s", "comparator", "macro_r2", "macro_rmse", "macro_mae", "prior_fpcr_folds", "fusion_fpcr_folds"]].to_string(index=False), flush=True)

        return {
            "folds": df_folds,
            "summary": summary,
            "selection_counts": df_sel,
            "prefix_rows": prefix_rows,
            "baseline_repro_max_diff": baseline_diff,
        }


if __name__ == "__main__":
    run_exp1()
