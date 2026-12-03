"""Helper utility to print formatted verification summaries of all falsification CSVs."""
from __future__ import annotations

import json
from pathlib import Path
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[2]
RES = REPO_ROOT / "results" / "falsification"


def main() -> None:
    manifest = json.loads((RES / "environment_and_audit_manifest.json").read_text(encoding="utf-8"))
    print("=== MANIFEST & ZERO-LEAKAGE AUDIT ===")
    print(json.dumps(manifest, indent=2, ensure_ascii=False))

    print("\n=== EXP 1: MACRO SUMMARY (CO2 & CO) ===")
    e1_sum = pd.read_csv(RES / "exp1_summary.csv")
    print(e1_sum.to_string(index=False))

    print("\n=== EXP 1: SELECTION COUNTS ===")
    e1_sel = pd.read_csv(RES / "exp1_selection_counts.csv")
    print(e1_sel.to_string(index=False))

    print("\n=== EXP 1: PER-HEAT CO2 AT SETTING A (d_g) ===")
    e1_f = pd.read_csv(RES / "exp1_folds.csv")
    piv = e1_f[
        (e1_f.setting == "A_dg_90s")
        & (e1_f.gas == "CO2")
        & (e1_f.comparator.isin(["prior_fpcr", "fusion_orig", "fusion_sym", "inner_cv_selected"]))
    ].pivot_table(index=["interval_s", "heat"], columns="comparator", values=["r2", "rmse", "mae"])
    print(piv.round(4).to_string())

    print("\n=== EXP 2: DECOMPOSITION SUMMARY ===")
    e2_dec = pd.read_csv(RES / "exp2_decomposition_summary.csv")
    print(e2_dec.to_string(index=False))

    print("\n=== EXP 2: PERMUTATION SUMMARY (N=200) ===")
    e2_perm = pd.read_csv(RES / "exp2_permutation_summary.csv")
    print(e2_perm.to_string(index=False))

    print("\n=== EXP 3: SUBSET RETRAINING SUMMARY (CO2) ===")
    e3_sum = pd.read_csv(RES / "exp3_subset_summary.csv")
    print(e3_sum[e3_sum.gas == "CO2"].to_string(index=False))

    print("\n=== EXP 3: PAIRED SIGNIFICANCE (CO2) ===")
    e3_sig = pd.read_csv(RES / "exp3_paired_significance.csv")
    print(e3_sig[e3_sig.gas == "CO2"].to_string(index=False))

    print("\n=== EXP 4A: NARROW-LINE PHYSICS SUMMARY ===")
    e4a = pd.read_csv(RES / "exp4a_physics_summary.csv")
    print(e4a.to_string(index=False))

    print("\n=== EXP 4B: CROSS-SPECTROMETER LOSO SUMMARY ===")
    e4b = pd.read_csv(RES / "exp4b_loso_summary.csv")
    print(e4b.to_string(index=False))

    print("\n=== EXP 4B: PER-HEAT CO2 LOSO (SETTING A) ===")
    e4b_h = pd.read_csv(RES / "exp4b_loso_heats.csv")
    print(
        e4b_h[(e4b_h.setting == "A_dg_90s") & (e4b_h.gas == "CO2") & (e4b_h.interval_s.isin([0.0, 5.0]))][
            ["split", "heat", "interval_s", "comparator", "r2", "rmse", "max_pref_zscore", "pref_clipped_dims"]
        ].to_string(index=False)
    )


if __name__ == "__main__":
    main()
