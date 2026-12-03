"""Experiment 4: Metallurgical Narrow Emission Lines & Cross-Spectrometer LOSO.

Part 4A: Metallurgical Narrow-Line Feature Ablation (10-Heat H1 Nested LOHO)
- Extracts local integrated intensities, narrow-peak-to-shoulder contrasts, two-color
  pyrometry ratio (550-600 vs 800-850 nm), and 65,535 saturation fraction from raw
  2,047-channel spectra (`raw/6*.npz`):
  Na D (586-592 nm), K I doublet (763-773 nm), Fe/Ca/Mn windows (420-440, 515-535,
  615-625, 650-662 nm), O I triplet (775-780 nm).
- Applies identical causal rolling/difference operators (`15 s` mean, `10 s` diff,
  `60 s` trend, `3 s - 15 s` shock) and evaluates symmetric `fpcr`-base Ridge (`fusion_physics`).
- Executes >= 40 end-to-end raw `x[:cut+1]` truncated-prefix checks asserting `< 1e-10`.

Part 4B: Cross-Spectrometer Generalization (Leave-One-Spectrometer-Out, LOSO)
- 6B group (4 heats): 6B03205, 6B03206, 6B03270, 6B03271
- 6C group (6 heats): 6C02057, 6C02058, 6C02059, 6C02060, 6C02107, 6C02108
- 6C regular group (5 heats): 6C02058, 6C02059, 6C02060, 6C02107, 6C02108
- Evaluates:
  (1) Train 6B (inner 4-fold LOHO) -> Test 6C (all 6 heats & 5 regular heats)
  (2) Train 6C all 6 (inner 6-fold LOHO) -> Test 6B (4 heats)
  (3) Train 6C regular 5 (inner 5-fold LOHO) -> Test 6B (4 heats)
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
    HEATS_6B,
    HEATS_6C,
    HEATS_6C_REG,
    H1Evaluator,
    RESULTS_DIR,
    SYM_ALPHAS,
    SYM_STRENGTHS,
    build_h1_data_map,
    feedback_h1,
    grid_h1,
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


def _eval_4a_nested_loho(data_map: dict[str, dict], setting_name: str, lead_fn) -> list[dict]:
    """Run 10-heat H1 Nested LOHO comparing prior_fpcr, fusion_sym (32-band), and fusion_physics."""
    ev = H1Evaluator(data_map, lead_fn)
    rows = []

    for h in HEATS:
        tr = tuple(j for j in HEATS if j != h)
        for g in (0, 1):
            gas_name = ("CO2", "CO")[g]
            inner_list = []
            names = None
            for j in tr:
                sub = tuple(k for k in tr if k != j)
                ps_j, d_j = ev.candidates_sym(
                    sub, j, g, alphas=SYM_ALPHAS, strengths=SYM_STRENGTHS, include_physics=True
                )
                names = sorted(ps_j)
                v_j = np.stack([ps_j[n] for n in names])
                y_j = data_map[j]["y"][data_map[j]["idx"], g]
                inner_list.append(np.stack([grid_h1(v_j, y_j, d_j, s, data_map[j]["dt"]) for s in POSITIVE_STEPS]))
            scores = np.mean(inner_list, axis=0)
            ps_outer, d_outer = ev.candidates_sym(
                tr, h, g, alphas=SYM_ALPHAS, strengths=SYM_STRENGTHS, include_physics=True
            )
            assert names == sorted(ps_outer)

            y = data_map[h]["y"][data_map[h]["idx"], g]
            dt = data_map[h]["dt"]

            groups = {
                "prior_fpcr": np.array([names.index("prior_fpcr")]),
                "process_template": np.array([names.index("process_template")]),
                "fusion_sym": np.array([i for i, n in enumerate(names) if model_family(n) == "fusion"]),
                "fusion_physics": np.array([i for i, n in enumerate(names) if model_family(n) == "fusion_physics"]),
                "fusion_physics_fpcr": np.array([i for i, n in enumerate(names) if n.startswith("fusion_physics_fpcr_")]),
                "spectral_physics": np.array([i for i, n in enumerate(names) if model_family(n) == "spectral_physics"]),
                "inner_cv_all_with_physics": np.arange(len(names)),
            }

            for comp, ids in groups.items():
                assert len(ids) > 0, f"Empty candidate group for {comp}"
                base_idx = int(ids[int(np.argmax(scores[0, ids, 0]))])
                for step in ALL_STEPS:
                    if step == 0.0:
                        b = base_idx
                        gain = 0.0
                        inn = float(scores[0, b, 0])
                        vv = ps_outer[names[b]].copy()
                    else:
                        si = POSITIVE_STEPS.index(step)
                        r = scores[si, ids, :]
                        ii, jj = np.unravel_index(int(np.argmax(r)), r.shape)
                        b = int(ids[ii])
                        gain = float(GAINS[jj])
                        inn = float(r[ii, jj])
                        vv, _ = feedback_h1(ps_outer[names[b]], y, d_outer, step, gain, dt)
                        chk = replay_feedback_h1(ps_outer[names[b]], y, d_outer, step, gain, dt)
                        assert float(np.max(np.abs(chk - vv))) < 1e-10

                    rows.append({
                        "setting": setting_name,
                        "heat": h,
                        "gas": gas_name,
                        "interval_s": float(step),
                        "comparator": comp,
                        "model": names[b],
                        "gain": gain,
                        "lead_s": int(d_outer),
                        "inner_r2": inn,
                        "n": int(len(y)),
                        **score_predictions(y, vv),
                    })
    return rows


def _eval_4b_loso_split(
    map_full: dict[str, dict],
    map_spec_only: dict[str, dict],
    train_heats: tuple[str, ...],
    test_heats: tuple[str, ...],
    split_name: str,
    setting_name: str,
    lead_fn,
) -> list[dict]:
    """Train strictly on `train_heats` (inner LOHO within `train_heats`) and test on `test_heats`."""
    assert set(train_heats).isdisjoint(set(test_heats)), "Train/test spectrometer overlap!"
    ev_full = H1Evaluator(map_full, lead_fn)
    ev_spec = H1Evaluator(map_spec_only, lead_fn)

    rows = []
    for g in (0, 1):
        gas_name = ("CO2", "CO")[g]
        d_outer = ev_full.lead(train_heats, g)

        # Inner LOHO strictly inside train_heats for `full` pref pool (includes process_template, prior_fpcr, fusion_sym, fusion_physics)
        inner_full = []
        inner_mean = []
        inner_spec = []
        names_full = None
        for j in train_heats:
            sub = tuple(k for k in train_heats if k != j)
            ps_j, d_j = ev_full.candidates_sym(
                sub, j, g, alphas=SYM_ALPHAS, strengths=SYM_STRENGTHS, include_physics=True
            )
            names_full = sorted(ps_j)
            y_j = map_full[j]["y"][map_full[j]["idx"], g]
            dt_j = map_full[j]["dt"]
            v_j = np.stack([ps_j[n] for n in names_full])
            inner_full.append(np.stack([grid_h1(v_j, y_j, d_j, s, dt_j) for s in POSITIVE_STEPS]))

            # fpca_mean_only inner scores
            v_mean_j = np.maximum(0.0, ev_full.prior(sub, j, d_j, g)["mean"])[None, :]
            inner_mean.append(np.stack([grid_h1(v_mean_j, y_j, d_j, s, dt_j) for s in POSITIVE_STEPS]))

            # prior_fpcr_spec_only inner scores
            d_j_spec = ev_spec.lead(sub, g)
            v_spec_j = np.maximum(0.0, ev_spec.prior(sub, j, d_j_spec, g)["fpcr"])[None, :]
            inner_spec.append(np.stack([grid_h1(v_spec_j, y_j, d_j_spec, s, dt_j) for s in POSITIVE_STEPS]))

        scores_full = np.mean(inner_full, axis=0)  # (len(POSITIVE_STEPS), n_models, len(GAINS))
        scores_mean = np.mean(inner_mean, axis=0)  # (len(POSITIVE_STEPS), 1, len(GAINS))
        scores_spec = np.mean(inner_spec, axis=0)  # (len(POSITIVE_STEPS), 1, len(GAINS))

        groups_full = {
            "process_template": np.array([names_full.index("process_template")]),
            "prior_fpcr": np.array([names_full.index("prior_fpcr")]),
            "fusion_sym": np.array([i for i, n in enumerate(names_full) if model_family(n) == "fusion"]),
            "fusion_physics": np.array([i for i, n in enumerate(names_full) if model_family(n) == "fusion_physics"]),
            "fusion_physics_fpcr": np.array([i for i, n in enumerate(names_full) if n.startswith("fusion_physics_fpcr_")]),
        }

        # Measure startup `pref` shift (max |z-score| before [-3, 3] clip) from train spectrometer to each test heat
        z_tr = np.stack([map_spec_only[j]["pref"] for j in train_heats])
        z_mu = z_tr.mean(0)
        z_sd = np.maximum(z_tr.std(0), 1e-5)

        for h in test_heats:
            ps_h, d_h = ev_full.candidates_sym(
                train_heats, h, g, alphas=SYM_ALPHAS, strengths=SYM_STRENGTHS, include_physics=True
            )
            assert d_h == d_outer and sorted(ps_h) == names_full
            v_mean_h = np.maximum(0.0, ev_full.prior(train_heats, h, d_outer, g)["mean"])
            v_spec_h = np.maximum(0.0, ev_spec.prior(train_heats, h, d_outer, g)["fpcr"])

            y_h = map_full[h]["y"][map_full[h]["idx"], g]
            dt_h = map_full[h]["dt"]
            raw_z_shift = np.abs((map_spec_only[h]["pref"] - z_mu) / z_sd)
            max_pref_z = float(np.max(raw_z_shift))
            clipped_dims = int(np.sum(raw_z_shift > 3.0))

            # Evaluate standard groups from full pool
            for comp, ids in groups_full.items():
                base_idx = int(ids[int(np.argmax(scores_full[0, ids, 0]))])
                for step in ALL_STEPS:
                    if step == 0.0:
                        b = base_idx
                        gain = 0.0
                        inn = float(scores_full[0, b, 0])
                        vv = ps_h[names_full[b]].copy()
                    else:
                        si = POSITIVE_STEPS.index(step)
                        r = scores_full[si, ids, :]
                        ii, jj = np.unravel_index(int(np.argmax(r)), r.shape)
                        b = int(ids[ii])
                        gain = float(GAINS[jj])
                        inn = float(r[ii, jj])
                        vv, _ = feedback_h1(ps_h[names_full[b]], y_h, d_outer, step, gain, dt_h)

                    rows.append({
                        "setting": setting_name,
                        "split": split_name,
                        "n_train_heats": len(train_heats),
                        "heat": h,
                        "spectrometer_test": h[:2],
                        "is_regular_heat": bool(h != "6C02057"),
                        "gas": gas_name,
                        "interval_s": float(step),
                        "comparator": comp,
                        "model": names_full[b],
                        "gain": gain,
                        "lead_s": int(d_outer),
                        "inner_r2": inn,
                        "max_pref_zscore": max_pref_z,
                        "pref_clipped_dims": clipped_dims,
                        "n": int(len(y_h)),
                        **score_predictions(y_h, vv),
                    })

            # Evaluate fpca_mean_only & prior_fpcr_spec_only
            for comp, sc_single, v_single in [
                ("fpca_mean_only", scores_mean, v_mean_h),
                ("prior_fpcr_spec_only", scores_spec, v_spec_h),
            ]:
                for step in ALL_STEPS:
                    if step == 0.0:
                        gain = 0.0
                        inn = float(sc_single[0, 0, 0])
                        vv = v_single.copy()
                    else:
                        si = POSITIVE_STEPS.index(step)
                        jj = int(np.argmax(sc_single[si, 0, :]))
                        gain = float(GAINS[jj])
                        inn = float(sc_single[si, 0, jj])
                        vv, _ = feedback_h1(v_single, y_h, d_outer, step, gain, dt_h)

                    rows.append({
                        "setting": setting_name,
                        "split": split_name,
                        "n_train_heats": len(train_heats),
                        "heat": h,
                        "spectrometer_test": h[:2],
                        "is_regular_heat": bool(h != "6C02057"),
                        "gas": gas_name,
                        "interval_s": float(step),
                        "comparator": comp,
                        "model": comp,
                        "gain": gain,
                        "lead_s": int(d_outer),
                        "inner_r2": inn,
                        "max_pref_zscore": max_pref_z,
                        "pref_clipped_dims": clipped_dims,
                        "n": int(len(y_h)),
                        **score_predictions(y_h, vv),
                    })

    return rows


def run_exp4(raw_bundle: dict[str, dict] | None = None) -> dict:
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)
    with threadpool_limits(limits=1):
        if raw_bundle is None or "z_phys" not in next(iter(raw_bundle.values())):
            print("[Exp 4] Loading full-resolution 2047-channel raw spectra & extracting causal narrow-line features ...", flush=True)
            raw_bundle = load_raw_and_cache_arrays(include_physics=True)

        map_full = build_h1_data_map(raw_bundle, pref_mode="full", include_physics=True)
        map_spec_only = build_h1_data_map(raw_bundle, pref_mode="spec_only", include_physics=True)

        # End-to-end raw `x[:cut+1]` truncated-prefix consistency test on physics pipeline (6 heats x 5 cuts x 2 gases = 60 checks!)
        print("[Exp 4A] Running end-to-end raw 2047-channel truncated-prefix checks for fusion_physics ...", flush=True)
        prefix_rows = run_truncated_prefix_checks(
            raw_bundle,
            make_train_median_lead_fn(),
            heats_to_test=("6B03205", "6B03206", "6C02057", "6C02058", "6C02059", "6C02108"),
            include_physics=True,
            pref_mode="full",
            experiment_tag="exp4a_physics_narrow_lines",
        )
        prefix_max = max(r["max_abs_diff"] for r in prefix_rows)
        assert len(prefix_rows) >= 30 and prefix_max < 1e-10
        print(f"[Exp 4A] Physics truncated-prefix checks passed: {len(prefix_rows)} re-executions, max diff = {prefix_max:.3e}", flush=True)

        settings = [
            ("A_dg_90s", make_train_median_lead_fn()),
            ("B_fixed_30s", make_fixed_lead_fn(30)),
        ]

        # Part 4A: 10-heat H1 Nested LOHO
        rows_4a = []
        for s_name, l_fn in settings:
            print(f"[Exp 4A] Running 10-heat Nested LOHO narrow-line ablation: {s_name} ...", flush=True)
            rows_4a.extend(_eval_4a_nested_loho(map_full, s_name, l_fn))

        df_4a_folds = pd.DataFrame(rows_4a)
        df_4a_summary = (
            df_4a_folds.groupby(["setting", "gas", "interval_s", "comparator"], as_index=False)
            .agg(
                macro_r2=("r2", "mean"),
                macro_rmse=("rmse", "mean"),
                macro_mae=("mae", "mean"),
                median_r2=("r2", "median"),
                worst_r2=("r2", "min"),
                heats=("heat", "nunique"),
                total_points=("n", "sum"),
            )
        )

        # Part 4B: Cross-Spectrometer LOSO (6B <-> 6C)
        loso_splits = [
            ("Train_6B_4heats__Test_6C", HEATS_6B, HEATS_6C),
            ("Train_6C_all6__Test_6B", HEATS_6C, HEATS_6B),
            ("Train_6C_reg5__Test_6B", HEATS_6C_REG, HEATS_6B),
        ]
        rows_4b = []
        for s_name, l_fn in settings:
            for sp_name, tr_h, te_h in loso_splits:
                print(f"[Exp 4B] Running Cross-Spectrometer LOSO: {s_name} | {sp_name} ...", flush=True)
                rows_4b.extend(_eval_4b_loso_split(map_full, map_spec_only, tr_h, te_h, sp_name, s_name, l_fn))

        df_4b_heats = pd.DataFrame(rows_4b)

        # Summarize 4B across all test heats in each split, plus 6C_reg5 subset when testing on 6C
        sum_all = (
            df_4b_heats.groupby(["setting", "split", "n_train_heats", "gas", "interval_s", "comparator"], as_index=False)
            .agg(
                test_group=("spectrometer_test", lambda s: f"{s.iloc[0]}_all{len(s)}"),
                n_test_heats=("heat", "nunique"),
                macro_r2=("r2", "mean"),
                macro_rmse=("rmse", "mean"),
                macro_mae=("mae", "mean"),
                median_r2=("r2", "median"),
                worst_r2=("r2", "min"),
                mean_max_pref_z=("max_pref_zscore", "mean"),
                mean_clipped_dims=("pref_clipped_dims", "mean"),
            )
        )
        # Also report 6B -> 6C_reg5 (excluding 6C02057 on the test side) for clean apples-to-apples regular-clock comparison
        sub_6c_reg = df_4b_heats[
            (df_4b_heats.split == "Train_6B_4heats__Test_6C") & (df_4b_heats.is_regular_heat)
        ]
        sum_6c_reg = (
            sub_6c_reg.groupby(["setting", "split", "n_train_heats", "gas", "interval_s", "comparator"], as_index=False)
            .agg(
                test_group=("spectrometer_test", lambda s: "6C_reg5"),
                n_test_heats=("heat", "nunique"),
                macro_r2=("r2", "mean"),
                macro_rmse=("rmse", "mean"),
                macro_mae=("mae", "mean"),
                median_r2=("r2", "median"),
                worst_r2=("r2", "min"),
                mean_max_pref_z=("max_pref_zscore", "mean"),
                mean_clipped_dims=("pref_clipped_dims", "mean"),
            )
        )
        df_4b_summary = pd.concat([sum_all, sum_6c_reg], ignore_index=True).sort_values(
            ["setting", "split", "test_group", "gas", "interval_s", "comparator"]
        )

        df_4a_folds.to_csv(RESULTS_DIR / "exp4a_physics_folds.csv", index=False)
        df_4a_summary.to_csv(RESULTS_DIR / "exp4a_physics_summary.csv", index=False)
        df_4b_heats.to_csv(RESULTS_DIR / "exp4b_loso_heats.csv", index=False)
        df_4b_summary.to_csv(RESULTS_DIR / "exp4b_loso_summary.csv", index=False)
        pd.DataFrame(prefix_rows).to_csv(RESULTS_DIR / "exp4_prefix_checks.csv", index=False)

        print("\n=== [Exp 4A] CO2 Physics Narrow-Line Summary ===", flush=True)
        print(
            df_4a_summary[(df_4a_summary.gas == "CO2") & (df_4a_summary.interval_s.isin([0.0, 5.0]))][
                ["setting", "interval_s", "comparator", "macro_r2", "macro_rmse", "macro_mae"]
            ].to_string(index=False),
            flush=True,
        )

        print("\n=== [Exp 4B] CO2 Cross-Spectrometer LOSO Summary (Setting A: d_g) ===", flush=True)
        print(
            df_4b_summary[
                (df_4b_summary.setting == "A_dg_90s")
                & (df_4b_summary.gas == "CO2")
                & (df_4b_summary.interval_s.isin([0.0, 5.0]))
            ][
                ["split", "test_group", "interval_s", "comparator", "macro_r2", "macro_rmse", "mean_max_pref_z"]
            ].to_string(index=False),
            flush=True,
        )

        return {
            "exp4a_folds": df_4a_folds,
            "exp4a_summary": df_4a_summary,
            "exp4b_heats": df_4b_heats,
            "exp4b_summary": df_4b_summary,
            "prefix_rows": prefix_rows,
        }


if __name__ == "__main__":
    run_exp4()
