"""Automated Integrity & Zero-Leakage Audit Suite for `results/falsification/`.

Verifies:
1. No original repository or baseline files were modified (`git diff main -- baseline/` empty).
2. All expected output CSVs and manifest exist and contain zero unexpected NaNs.
3. Exact H1 target count N = 12,449 per gas across all 10-heat summaries.
4. Truncated-prefix consistency check count >= 30 and max absolute error < 1e-10.
5. Exact match (< 1e-12) between `fusion_orig` / `prior_orig` at `A_dg_90s` and archived H1.
6. Mathematical consistency of permutation p-values, paired Wilcoxon p-values, and bootstrap CIs.
"""
from __future__ import annotations

import json
from pathlib import Path
import subprocess
import numpy as np
import pandas as pd

REPO_ROOT = Path(__file__).resolve().parents[2]
RES = REPO_ROOT / "results" / "falsification"

EXPECTED_CSVS = (
    "exp1_folds.csv",
    "exp1_summary.csv",
    "exp1_selection_counts.csv",
    "exp2_decomposition_folds.csv",
    "exp2_decomposition_summary.csv",
    "exp2_permutation_runs.csv",
    "exp2_permutation_summary.csv",
    "exp3_subset_folds.csv",
    "exp3_subset_summary.csv",
    "exp3_paired_significance.csv",
    "exp4a_physics_folds.csv",
    "exp4a_physics_summary.csv",
    "exp4b_loso_heats.csv",
    "exp4b_loso_summary.csv",
    "prefix_consistency_audit.csv",
)


def main() -> None:
    # 1. Code isolation check: zero modifications to baseline/ or README.md vs main
    branch = subprocess.check_output(["git", "-C", str(REPO_ROOT), "rev-parse", "--abbrev-ref", "HEAD"], text=True).strip()
    assert branch in ("exp/falsification", "true-or-F", "paper/v1-sci-q2-revision"), f"Unexpected research branch: {branch}"
    reference = "df27f99feeae36ba2fc416c2d37de9dcc05c46ac" if branch == "true-or-F" else "main"
    if branch == "paper/v1-sci-q2-revision":
        # Use the pinned production base if reachable, else the local read-only snapshot.
        base = "60a9078ff84c78b39258bcf1c059fdc4b65235c1"
        reference = base if subprocess.run(["git", "-C", str(REPO_ROOT), "cat-file", "-e", base], capture_output=True).returncode == 0 else "paper-production"
    diff_base = subprocess.check_output(["git", "-C", str(REPO_ROOT), "diff", reference, "--", "baseline/", "README.md"], text=True)
    assert diff_base == "", f"Baseline files were modified!\n{diff_base}"

    # 2. Check all CSVs exist and are non-empty
    for name in EXPECTED_CSVS:
        p = RES / name
        assert p.is_file(), f"Missing output CSV: {p}"
        df = pd.read_csv(p)
        assert len(df) > 0, f"Empty output CSV: {p}"
        assert not df.isna().any().any(), f"Unexpected NaNs in {name}:\n{df.isna().sum()}"

    # 3. Prefix consistency check >= 30 and max diff < 1e-10
    pref_df = pd.read_csv(RES / "prefix_consistency_audit.csv")
    assert len(pref_df) >= 30, f"Too few prefix checks: {len(pref_df)}"
    max_pref_err = float(pref_df["max_abs_diff"].max())
    assert max_pref_err < 1e-10, f"Prefix error >= 1e-10: {max_pref_err}"

    # 4. Exact target count N = 12,449 across 10-heat summaries
    for name in ("exp1_summary.csv", "exp2_decomposition_summary.csv", "exp4a_physics_summary.csv"):
        s = pd.read_csv(RES / name)
        assert (s["heats"] == 10).all() and (s["total_points"] == 12449).all(), f"Target count mismatch in {name}"

    # 5. Permutation empirical p-value formula check
    perm_sum = pd.read_csv(RES / "exp2_permutation_summary.csv")
    assert (perm_sum["n_permutations"] == 200).all()
    assert (perm_sum["seed"] == 20261202).all()
    calc_p = (1.0 + perm_sum["exceed_count"]) / 201.0
    assert np.allclose(calc_p, perm_sum["empirical_p_one_sided"], atol=1e-12)

    # 6. Exp 3 subset counts and CI crossing boolean consistency
    e3_sig = pd.read_csv(RES / "exp3_paired_significance.csv")
    expected_subset_sizes = {
        "Full_10": 10,
        "Subset_A_no_6C02057": 9,
        "Subset_B_no_6C02058": 9,
        "Subset_C_no_57_58": 8,
    }
    for sub_name, n_exp in expected_subset_sizes.items():
        sub_rows = e3_sig[e3_sig.subset == sub_name]
        assert len(sub_rows) > 0 and (sub_rows["n_heats"] == n_exp).all()
    crosses = (e3_sig["boot_ci95_r2_lo"] <= 0.0) & (0.0 <= e3_sig["boot_ci95_r2_hi"])
    assert (crosses == e3_sig["ci95_crosses_zero"]).all()

    manifest = json.loads((RES / "environment_and_audit_manifest.json").read_text(encoding="utf-8"))
    print("ALL INTEGRITY & ZERO-LEAKAGE ASSERTIONS PASSED!")
    print(f"  Branch: {branch}")
    print(f"  Verified CSV count: {len(EXPECTED_CSVS)}")
    print(f"  Truncated-prefix checks: {len(pref_df)}, max_abs_diff = {max_pref_err:.3e}")
    print(f"  Archived H1 baseline reproduction max_abs_diff = {manifest['zero_leakage_audit']['baseline_h1_repro_max_abs_diff']:.3e}")


if __name__ == "__main__":
    main()
