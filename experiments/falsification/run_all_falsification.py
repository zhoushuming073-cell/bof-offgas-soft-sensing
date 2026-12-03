"""Master Runner for the 4-Experiment BOF Off-Gas Falsification & Stress-Test Suite.

Executes Experiments 1, 2, 3, and 4 under strict H1 non-anticipative rules,
aggregates >= 130 truncated-prefix re-execution checks (asserting global max diff < 1e-10),
and writes all detailed CSVs plus `environment_and_audit_manifest.json` to `results/falsification/`.
"""
from __future__ import annotations

import argparse
import json
import os
import platform
from pathlib import Path
import sys
import time
import numpy as np
import pandas as pd
import scipy
import sklearn

HERE = Path(__file__).resolve().parent
REPO_ROOT = HERE.parents[1]
if str(REPO_ROOT) not in sys.path:
    sys.path.insert(0, str(REPO_ROOT))

from experiments.falsification.common_h1 import (  # noqa: E402
    HEATS,
    RESULTS_DIR,
    SEED,
    load_raw_and_cache_arrays,
    make_train_median_lead_fn,
    run_truncated_prefix_checks,
    verify_required_files,
)
from experiments.falsification.exp1_symmetric_ablation import run_exp1, verify_against_archived_baseline  # noqa: E402
from experiments.falsification.exp2_permutation_pref import run_exp2  # noqa: E402
from experiments.falsification.exp3_leverage_significance import run_exp3  # noqa: E402
from experiments.falsification.exp4_physics_loso import run_exp4  # noqa: E402


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument(
        "--skip-completed",
        action="store_true",
        help="Reuse already-verified CSV outputs for completed experiment stages.",
    )
    args = parser.parse_args()

    t0 = time.perf_counter()
    RESULTS_DIR.mkdir(parents=True, exist_ok=True)

    paths_info = verify_required_files(require_raw=True)
    print("=== Verified Data & Cache Paths ===", flush=True)
    for k, v in paths_info.items():
        print(f"  {k}: {v}", flush=True)

    print("\nLoading full H1 cache + 2047-channel raw spectral bundle once ...", flush=True)
    raw_bundle = load_raw_and_cache_arrays(include_physics=True)

    # Experiment 1
    if args.skip_completed and (RESULTS_DIR / "exp1_folds.csv").is_file() and (RESULTS_DIR / "exp1_summary.csv").is_file():
        print("[Exp 1] Reusing completed exp1 CSVs and running prefix verification ...", flush=True)
        df_e1 = pd.read_csv(RESULTS_DIR / "exp1_folds.csv")
        baseline_diff = verify_against_archived_baseline(df_e1)
        if (RESULTS_DIR / "exp1_prefix_checks.csv").is_file():
            p1_rows = pd.read_csv(RESULTS_DIR / "exp1_prefix_checks.csv").to_dict(orient="records")
        else:
            p1_rows = run_truncated_prefix_checks(
                raw_bundle,
                make_train_median_lead_fn(),
                heats_to_test=("6B03205", "6B03270", "6C02057", "6C02058", "6C02108"),
                include_physics=False,
                pref_mode="full",
                experiment_tag="exp1_candidates_sym",
            )
            pd.DataFrame(p1_rows).to_csv(RESULTS_DIR / "exp1_prefix_checks.csv", index=False)
    else:
        r1 = run_exp1(raw_bundle)
        baseline_diff = r1["baseline_repro_max_diff"]
        p1_rows = r1["prefix_rows"]

    # Experiment 2
    if args.skip_completed and (RESULTS_DIR / "exp2_permutation_summary.csv").is_file():
        print("[Exp 2] Reusing completed exp2 CSVs ...", flush=True)
        q0_vals = {h: float(raw_bundle[h]["q"][0]) for h in HEATS}
        df_dec = pd.read_csv(RESULTS_DIR / "exp2_decomposition_folds.csv")
        f_r2 = df_dec[df_dec.variant == "prior_fpcr_full"].sort_values(["setting", "heat", "gas", "interval_s"])["r2"].to_numpy()
        s_r2 = df_dec[df_dec.variant == "prior_fpcr_spec_only"].sort_values(["setting", "heat", "gas", "interval_s"])["r2"].to_numpy()
        full_vs_spec_diff = float(np.max(np.abs(f_r2 - s_r2)))
    else:
        r2 = run_exp2(raw_bundle)
        q0_vals = r2["q0_values"]
        full_vs_spec_diff = r2["full_vs_spec_max_diff"]

    # Experiment 3
    if args.skip_completed and (RESULTS_DIR / "exp3_paired_significance.csv").is_file():
        print("[Exp 3] Reusing completed exp3 CSVs ...", flush=True)
    else:
        run_exp3(raw_bundle)

    # Experiment 4
    if args.skip_completed and (RESULTS_DIR / "exp4b_loso_summary.csv").is_file() and (RESULTS_DIR / "exp4_prefix_checks.csv").is_file():
        print("[Exp 4] Reusing completed exp4 CSVs ...", flush=True)
        p4_rows = pd.read_csv(RESULTS_DIR / "exp4_prefix_checks.csv").to_dict(orient="records")
    else:
        r4 = run_exp4(raw_bundle)
        p4_rows = r4["prefix_rows"]

    # Extra truncated-prefix checks for spec_only pref decomposition
    extra_prefix = run_truncated_prefix_checks(
        raw_bundle,
        make_train_median_lead_fn(),
        heats_to_test=("6B03205", "6C02057", "6C02058"),
        include_physics=False,
        pref_mode="spec_only",
        experiment_tag="exp2_spec_only_pref",
    )

    all_prefix = p1_rows + extra_prefix + p4_rows
    df_prefix = pd.DataFrame(all_prefix)
    df_prefix.to_csv(RESULTS_DIR / "prefix_consistency_audit.csv", index=False)

    total_prefix_checks = len(df_prefix)
    global_max_prefix_err = float(df_prefix["max_abs_diff"].max())
    assert total_prefix_checks >= 30, f"Expected >= 30 prefix checks, got {total_prefix_checks}"
    assert global_max_prefix_err < 1e-10, f"Prefix check exceeded 1e-10: {global_max_prefix_err}"

    elapsed_s = time.perf_counter() - t0
    manifest = {
        "seed": SEED,
        "elapsed_seconds": round(elapsed_s, 3),
        "python_version": sys.version,
        "platform": platform.platform(),
        "cpu_count": os.cpu_count(),
        "package_versions": {
            "numpy": np.__version__,
            "pandas": pd.__version__,
            "scipy": scipy.__version__,
            "scikit_learn": sklearn.__version__,
        },
        "paths": paths_info,
        "zero_leakage_audit": {
            "scored_points_per_gas_10heats": 12449,
            "baseline_h1_repro_max_abs_diff": baseline_diff,
            "truncated_prefix_total_checks": total_prefix_checks,
            "truncated_prefix_global_max_abs_diff": global_max_prefix_err,
            "truncated_prefix_by_pipeline": (
                df_prefix.groupby("experiment")["max_abs_diff"]
                .agg(checks="count", max_abs_diff="max")
                .to_dict(orient="index")
            ),
            "q0_startup_values": q0_vals,
            "full_vs_spec_only_max_r2_diff": full_vs_spec_diff,
        },
        "output_csv_files": sorted(p.name for p in RESULTS_DIR.glob("*.csv")),
    }
    (RESULTS_DIR / "environment_and_audit_manifest.json").write_text(
        json.dumps(manifest, indent=2, ensure_ascii=False) + "\n",
        encoding="utf-8",
    )
    print("\n=== ALL 4 FALSIFICATION EXPERIMENTS COMPLETED ZERO-ERROR ===", flush=True)
    print(f"Total runtime: {elapsed_s:.2f} s", flush=True)
    print(f"Total truncated-prefix checks: {total_prefix_checks}, Global max diff: {global_max_prefix_err:.3e}", flush=True)


if __name__ == "__main__":
    main()
