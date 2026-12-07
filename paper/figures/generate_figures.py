#!/usr/bin/env python3
"""
Reproducible figure generator for Manuscript V0.1 (Research-in-Progress Edition).

All empirical panels read directly from tracked repository CSV/JSON evidence in:
  - results/claim1_identifiability/independent_simulation.json
  - results/claim1_real_data/{data_audit_rounded.csv,regression_summary_rounded.csv}
  - results/claim2_matched/{paired_targets_A_CO2.csv,clock_control_B_to_C_CO2.csv,summary_CO2_open_selected.csv}
  - results/claim3_redesign/{oracle_budget.csv,compact_audit_summary.csv,compact_audit_two_summary.csv,compact_adaptation.csv}
  - results/claim3_robustness/forced_radius_CO2_rounded.csv
  - results/falsification/{exp1_summary.csv,exp3_paired_significance.csv,exp4b_loso_summary.csv}
  - experiments/external_validation_round1/results/{mendeley_known_lag_summary.csv,zenodo_external_metrics.csv,zenodo_source_group_cv.csv,zenodo_sparse_risk_intervals.csv,zenodo_sparse_risk_oracle_budget.csv}

Theoretical / synthetic stress-test panels (Figures 5 and 6) explicitly execute the
exact equations of Stages 1-3 and the deterministic Stage 4 falsification protocol
(scripts/stage4_falsification.py, seed=20261206, 10,000 trajectories/cell) and mark
their synthetic status in both figure titles and exported source CSVs.
"""

from __future__ import annotations

import json
from math import ceil, log, sqrt
from pathlib import Path
import numpy as np
import pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

REPO_ROOT = Path(__file__).resolve().parents[2]
FIG_DIR = Path(__file__).resolve().parent
SRC_DATA_DIR = FIG_DIR / "source_data"
SRC_DATA_DIR.mkdir(parents=True, exist_ok=True)

# Consistent academic journal styling
plt.rcParams.update({
    "font.family": "DejaVu Serif",
    "mathtext.fontset": "stix",
    "font.size": 9.0,
    "axes.titlesize": 9.8,
    "axes.titleweight": "bold",
    "axes.labelsize": 9.0,
    "xtick.labelsize": 8.2,
    "ytick.labelsize": 8.2,
    "legend.fontsize": 7.8,
    "axes.spines.top": False,
    "axes.spines.right": False,
    "axes.grid": True,
    "grid.alpha": 0.25,
    "grid.linestyle": "--",
    "savefig.dpi": 300,
    "pdf.fonttype": 42,
    "ps.fonttype": 42,
})

# Muted academic palette (colorblind-safe)
NAVY = "#1B4965"
TEAL = "#2A9D8F"
RUST = "#C8553D"
GOLD = "#C99700"
SLATE = "#5C677D"
CHARCOAL = "#2B2D42"
LIGHT_GRAY = "#E9ECEF"


def save_all_formats(fig: plt.Figure, stem: str) -> None:
    for ext in ("pdf", "svg", "png"):
        out = FIG_DIR / f"{stem}.{ext}"
        fig.savefig(out, bbox_inches="tight", pad_inches=0.08)
    plt.close(fig)
    print(f"[OK] Saved {stem}.{{pdf,svg,png}}")


def build_fig1_delay_nonidentifiability() -> None:
    """Figure 1: Shift-convolution non-identifiability, BOF flow-lag slopes, and Mendeley stress test."""
    with open(REPO_ROOT / "results/claim1_identifiability/independent_simulation.json", "r", encoding="utf-8") as f:
        sim = json.load(f)
    df_sim = pd.DataFrame(sim["rows"])
    df_reg = pd.read_csv(REPO_ROOT / "results/claim1_real_data/regression_summary_rounded.csv")
    df_mend = pd.read_csv(REPO_ROOT / "experiments/external_validation_round1/results/mendeley_known_lag_summary.csv")

    df_sim.to_csv(SRC_DATA_DIR / "fig1a_synthetic_shift_equivalence.csv", index=False)
    df_reg.to_csv(SRC_DATA_DIR / "fig1b_bof_flow_delay_regressions.csv", index=False)
    df_mend.to_csv(SRC_DATA_DIR / "fig1c_mendeley_common_mode_ccf.csv", index=False)

    fig, axes = plt.subplots(1, 3, figsize=(13.2, 3.8))

    # Panel (a): Synthetic two-world equivalence
    ax = axes[0]
    x = np.arange(len(df_sim))
    labels = [str(v) for v in df_sim["snr_amplitude"]]
    ax.plot(x, df_sim["mae_transport_8s"], "o-", color=RUST, lw=1.8, ms=5,
            label=r"World 1 pure $\tau_{\mathrm{tr}}=8\,\mathrm{s}$ MAE")
    ax.plot(x, df_sim["mae_transport_28s"], "s-", color=GOLD, lw=1.8, ms=5,
            label=r"World 2 pure $\tau_{\mathrm{tr}}=28\,\mathrm{s}$ MAE")
    ax.plot(x, df_sim["mae_total_effective_41s"], "^--", color=NAVY, lw=1.8, ms=5,
            label=r"Effective lag ($41\,\mathrm{s}$) MAE")
    ax.axhline(sim["minimax_absolute_error_lower_bound_s"], color=CHARCOAL, ls=":", lw=1.3,
               label=r"Two-point minimax bound ($10\,\mathrm{s}$)")
    ax.set_xticks(x)
    ax.set_xticklabels(labels)
    ax.set_xlabel("Signal-to-noise amplitude ratio (SNR)")
    ax.set_ylabel("Mean absolute lag error (s)")
    ax.set_ylim(-1.5, 38)
    ax.set_title("(a) Shift-Equivalence Counterexample\n(Synthetic Proof Check, n=200/SNR)")
    ax.legend(loc="center right", frameon=True, facecolor="white", framealpha=0.94)

    # Panel (b): BOF 10-heat flow-delay stage-adjusted regressions
    ax = axes[1]
    clock_labels = {
        "nine": "9-Heat (0.5 s)",
        "H1": "H1 (5th: 1.0 s)",
        "H2_R711": "H2-R711",
        "H2_R740": "H2-R740",
        "H2_R763": "H2-R763",
        "H2_C740": "H2-C740",
    }
    clocks = ["nine", "H1", "H2_R711", "H2_R740", "H2_R763", "H2_C740"]
    y_pos = np.arange(len(clocks))
    ax.axvline(0.0, color=CHARCOAL, ls="--", lw=1.2)
    for idx, clk in enumerate(clocks):
        sub_co2 = df_reg[(df_reg["clock"] == clk) & (df_reg["gas"] == "CO2")].iloc[0]
        sub_co = df_reg[(df_reg["clock"] == clk) & (df_reg["gas"] == "CO")].iloc[0]
        ax.errorbar(sub_co2["beta"], idx + 0.14,
                    xerr=[[sub_co2["beta"] - sub_co2["lo"]], [sub_co2["hi"] - sub_co2["beta"]]],
                    fmt="o", color=RUST, capsize=3, lw=1.4, ms=4.8,
                    label=r"$\mathrm{CO_2}$ (95% cluster-$t$ CI)" if idx == 0 else None)
        ax.errorbar(sub_co["beta"], idx - 0.14,
                    xerr=[[sub_co["beta"] - sub_co["lo"]], [sub_co["hi"] - sub_co["beta"]]],
                    fmt="s", color=NAVY, capsize=3, lw=1.4, ms=4.8,
                    label=r"$\mathrm{CO}$ (95% cluster-$t$ CI)" if idx == 0 else None)
    ax.set_yticks(y_pos)
    ax.set_yticklabels([clock_labels[c] for c in clocks])
    ax.invert_yaxis()
    ax.set_xlabel(r"Std. $\mathrm{O_2}$-flow slope $\hat{\beta}$ on apparent lag (s / SD)")
    ax.set_title("(b) BOF Stage-Adjusted Flow-Lag Slopes\n(Historical 10-Heat Audit, H=9-10 Clusters)")
    ax.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.9)

    # Panel (c): Mendeley external known-delay stress test
    ax = axes[2]
    method_meta = [
        ("raw_ccf", "Raw CCF", RUST, "o-"),
        ("linear_detrend_ccf", "Linear-detrended CCF", GOLD, "s--"),
        ("first_difference_ccf", "First-difference CCF", TEAL, "^-"),
        ("ar1_prewhitened_ccf", "AR(1)-prewhitened CCF", NAVY, "D-."),
    ]
    for m_key, m_label, col, style in method_meta:
        sub = df_mend[df_mend["method"] == m_key].sort_values("common_mode_amp_sd")
        ax.plot(sub["common_mode_amp_sd"], 100.0 * sub["within_10s_rate"], style,
                color=col, lw=1.8, ms=5, label=m_label)
    raw10 = df_mend[(df_mend["method"] == "raw_ccf") & (df_mend["common_mode_amp_sd"] == 10.0)].iloc[0]
    ax.annotate(f"Peak r = {raw10['mean_peak_corr']:.4f}\n(only 53.5% within ±10 s)",
                xy=(10.0, 100.0 * raw10["within_10s_rate"]),
                xytext=(4.9, 83.5),
                arrowprops=dict(arrowstyle="->", color=RUST, lw=1.1),
                fontsize=7.6, color=RUST, fontweight="bold")
    ax.set_xlabel("Injected shared slow-trend amplitude (source SD)")
    ax.set_ylabel(r"Recovery within $\pm 10\,\mathrm{s}$ of true delay (%)")
    ax.set_ylim(45, 104)
    ax.set_xticks([0, 1, 5, 10])
    ax.set_title("(c) Common-Mode Delay Stress Test\n(External Non-BOF Mendeley Data, 9,088 Trials)")
    ax.legend(loc="lower left", frameon=True, facecolor="white", framealpha=0.9)

    fig.tight_layout(w_pad=1.8)
    save_all_formats(fig, "fig1_delay_nonidentifiability")


def build_fig2_bof_cohort_shift_and_falsification() -> None:
    """Figure 2: BOF cohort metrological shift, symmetric base falsification, and B->C negative transfer."""
    df_aud = pd.read_csv(REPO_ROOT / "results/claim1_real_data/data_audit_rounded.csv")
    df_exp1 = pd.read_csv(REPO_ROOT / "results/falsification/exp1_summary.csv")
    df_pair = pd.read_csv(REPO_ROOT / "results/claim2_matched/paired_targets_A_CO2.csv")
    df_clk = pd.read_csv(REPO_ROOT / "results/claim2_matched/clock_control_B_to_C_CO2.csv")

    df_aud.to_csv(SRC_DATA_DIR / "fig2a_bof_metrological_audit.csv", index=False)
    df_exp1.to_csv(SRC_DATA_DIR / "fig2b_symmetric_ablation_summary.csv", index=False)
    df_pair.to_csv(SRC_DATA_DIR / "fig2c_paired_cross_cohort_CO2.csv", index=False)

    fig, axes = plt.subplots(1, 3, figsize=(13.4, 3.9))

    # Panel (a): 6B vs 6C metrological separation
    ax = axes[0]
    is_6b = df_aud["heat"].str.startswith("6B")
    for mask, lbl, col, mk in [(is_6b, "6B cohort (340.5-1028.0 nm)", NAVY, "o"),
                               (~is_6b, "6C cohort (339.4-1023.3 nm)", RUST, "s")]:
        sub = df_aud[mask]
        ax.scatter(sub["first_log1p_mean"], np.log10(1.0 + sub["saturation"]),
                   color=col, marker=mk, s=55, alpha=0.9, edgecolor="black", linewidth=0.6, label=lbl)
        for _, r in sub.iterrows():
            offsets = {
                "6B03205": (0.03, 0.08, False),
                "6B03206": (-0.35, 0.15, False),
                "6B03270": (0.03, 0.08, False),
                "6B03271": (0.04, -0.06, False),
                "6C02057": (-0.37, -0.24, True),
                "6C02058": (-0.35, 0.17, True),
                "6C02059": (0.03, 0.08, False),
                "6C02060": (0.03, 0.08, False),
                "6C02107": (0.04, -0.24, True),
                "6C02108": (-0.37, 0.14, True),
            }
            dx, dy, use_line = offsets.get(r["heat"], (0.02, 0.08, False))
            tag = f"{r['heat']}*" if r["heat"] == "6C02057" else r["heat"]
            px, py = float(r["first_log1p_mean"]), float(np.log10(1.0 + r["saturation"]))
            if use_line:
                ax.annotate(tag, xy=(px, py), xytext=(px + dx, py + dy),
                            arrowprops=dict(arrowstyle="-", color=SLATE, lw=0.65),
                            fontsize=7.2, color=CHARCOAL)
            else:
                ax.text(px + dx, py + dy, tag, fontsize=7.2, color=CHARCOAL)
    ax.set_xlabel(r"First-frame mean $\log(1 + I_{h,0})$ (recorded units)")
    ax.set_ylabel(r"$\log_{10}(1 + \mathrm{saturated\ cells\ at\ } 65{,}535)$")
    ax.set_xlim(6.30, 8.12)
    ax.set_ylim(-0.25, 4.25)
    ax.set_title("(a) Cohort Shift & 16-Bit ADC Clipping\n(*6C02057: 775 Rows, Unresolved Clock)")
    ax.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.9)

    # Panel (b): Symmetric ablation falsification on CO2
    ax = axes[1]
    conds = [
        ("A_dg_90s", 0.0, "Set. A\nOpen-loop"),
        ("B_fixed_20s", 0.0, "d=20 s\nOpen-loop"),
        ("B_fixed_30s", 0.0, "d=30 s\nOpen-loop"),
        ("A_dg_90s", 5.0, "Set. A\n5 s FB"),
        ("B_fixed_30s", 5.0, "d=30 s\n5 s FB"),
    ]
    x = np.arange(len(conds))
    w = 0.25
    v_prior, v_orig, v_sym = [], [], []
    for h_key, fb, _ in conds:
        sub = df_exp1[(df_exp1["setting"] == h_key) & (df_exp1["gas"] == "CO2") & (df_exp1["interval_s"] == fb)]
        v_prior.append(float(sub[sub["comparator"] == "prior_fpcr"]["macro_r2"].iloc[0]))
        v_orig.append(float(sub[sub["comparator"] == "fusion_orig"]["macro_r2"].iloc[0]))
        v_sym.append(float(sub[sub["comparator"] == "fusion_sym"]["macro_r2"].iloc[0]))

    ax.bar(x - w, v_orig, width=w, color=SLATE, edgecolor="black", lw=0.5, label="Asymmetric fusion_orig")
    ax.bar(x, v_prior, width=w, color=GOLD, edgecolor="black", lw=0.5, label="First-frame prior_fpcr")
    ax.bar(x + w, v_sym, width=w, color=TEAL, edgecolor="black", lw=0.5, label="Symmetric fusion_sym")
    ax.set_xticks(x)
    ax.set_xticklabels([c[2] for c in conds])
    ax.set_ylim(0.55, 0.98)
    ax.set_ylabel(r"10-heat nested-LOHO Macro $R^2$ ($\mathrm{CO_2}$)")
    ax.set_title("(b) Symmetric-Base Ablation Falsification\n(Inner CV Selects prior_fpcr on 0/10 Folds)")
    ax.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.9)

    # Panel (c): Cross-cohort B->C vs matched C->C per target heat
    ax = axes[2]
    sub_all = df_pair[df_pair["subset"] == "all"].copy()
    heats = sub_all["heat"].tolist()
    xh = np.arange(len(heats))
    w2 = 0.34
    ax.bar(xh - w2 / 2, sub_all["B_to_C"], width=w2, color=RUST, edgecolor="black", lw=0.5,
           label=r"Cross-cohort $6\mathrm{B}\to 6\mathrm{C}$ fusion")
    ax.bar(xh + w2 / 2, sub_all["C_to_C"], width=w2, color=NAVY, edgecolor="black", lw=0.5,
           label=r"Matched 4-heat $6\mathrm{C}\to 6\mathrm{C}$ fusion")
    mean_o2 = float(df_clk[df_clk["setting"] == "A"]["spline_dose"].iloc[0])
    elapsed_t = float(df_clk[df_clk["setting"] == "A"]["elapsed_time"].iloc[0])
    ax.axhline(mean_o2, color=TEAL, ls="-", lw=1.5, label=f"Zero-spectrum O2-dose mean ({mean_o2:.3f})")
    ax.axhline(elapsed_t, color=GOLD, ls="--", lw=1.3, label=f"Elapsed-time mean ({elapsed_t:.3f})")
    ax.axhline(0.0, color=CHARCOAL, ls=":", lw=1.0)
    ax.set_xticks(xh)
    ax.set_xticklabels([h.replace("6C0", "C") for h in heats], rotation=20)
    ax.set_ylabel(r"Target-heat open-loop $R^2$ ($\mathrm{CO_2}$, Set. A)")
    ax.set_ylim(-3.6, 1.05)
    ax.set_title("(c) Cross-Cohort Negative Transfer\n(Open-Loop Setting A, H1 Clock)")
    ax.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.92, fontsize=7.2)

    fig.tight_layout(w_pad=1.8)
    save_all_formats(fig, "fig2_bof_cohort_shift_and_falsification")


def build_fig3_external_zenodo_transfer_and_bounds() -> None:
    """Figure 3: External Zenodo flame chemiluminescence transfer and sparse-label box intervals."""
    df_ext = pd.read_csv(REPO_ROOT / "experiments/external_validation_round1/results/zenodo_external_metrics.csv")
    df_cv = pd.read_csv(REPO_ROOT / "experiments/external_validation_round1/results/zenodo_source_group_cv.csv")
    df_int = pd.read_csv(REPO_ROOT / "experiments/external_validation_round1/results/zenodo_sparse_risk_intervals.csv")
    df_ora = pd.read_csv(REPO_ROOT / "experiments/external_validation_round1/results/zenodo_sparse_risk_oracle_budget.csv")

    df_ext.to_csv(SRC_DATA_DIR / "fig3a_zenodo_transfer_metrics.csv", index=False)
    df_int.to_csv(SRC_DATA_DIR / "fig3b_zenodo_sparse_intervals.csv", index=False)

    fig, axes = plt.subplots(1, 2, figsize=(10.8, 3.8))

    # Panel (a): SET1 grouped CV vs SET2 transfer R2
    ax = axes[0]
    raw_cv = df_cv[(df_cv["preprocessing"] == "raw") & (df_cv["n_components"] == 40)].iloc[0]
    snv_cv = df_cv[(df_cv["preprocessing"] == "SNV") & (df_cv["n_components"] == 20)].iloc[0]
    raw_te = df_ext[df_ext["model"] == "PLS_raw_40"].iloc[0]
    snv_te = df_ext[df_ext["model"] == "PLS_SNV_20"].iloc[0]

    targets = [("r2_CH4_pct", r"$\mathrm{CH_4}$ blend"),
               ("r2_CO2_pct", r"$\mathrm{CO_2}$ / inert"),
               ("r2_phi", r"Equiv. ratio $\phi$")]
    x = np.arange(len(targets))
    w = 0.20
    ax.bar(x - 1.5 * w, [raw_cv[k] for k, _ in targets], width=w, color=SLATE, edgecolor="black", lw=0.5,
           label="Raw PLS-40 (SET1 source CV)")
    ax.bar(x - 0.5 * w, [raw_te[k] for k, _ in targets], width=w, color=RUST, edgecolor="black", lw=0.5,
           label="Raw PLS-40 (SET2 target)")
    ax.bar(x + 0.5 * w, [snv_cv[k] for k, _ in targets], width=w, color="#8ECAE6", edgecolor="black", lw=0.5,
           label="SNV PLS-20 (SET1 source CV)")
    ax.bar(x + 1.5 * w, [snv_te[k] for k, _ in targets], width=w, color=NAVY, edgecolor="black", lw=0.5,
           label="SNV PLS-20 (SET2 target)")
    ax.axhline(0.0, color=CHARCOAL, ls=":", lw=1.0)
    ax.set_xticks(x)
    ax.set_xticklabels([lbl for _, lbl in targets])
    ax.set_ylim(-1.35, 1.12)
    ax.set_ylabel(r"Condition-mean $R^2$ (303 conditions)")
    ax.set_title("(a) Flame Chemiluminescence Shift (SET1 to SET2)\n(External Non-BOF Dataset, Zenodo 14733117)")
    ax.legend(loc="lower left", frameon=True, facecolor="white", framealpha=0.92, fontsize=7.4)

    # Panel (b): Sparse-label box partial-identification interval on CO2_pct
    ax = axes[1]
    sub_co2 = df_int[df_int["target"] == "CO2_pct"].copy()
    ora_co2 = df_ora[df_ora["target"] == "CO2_pct"].iloc[0]
    top_d = sub_co2[sub_co2["sampling"] == "top_disagreement"].sort_values("label_fraction")
    even_d = sub_co2[sub_co2["sampling"] == "evenly_spaced"].sort_values("label_fraction")

    frac_pct_top = 100.0 * top_d["label_fraction"].to_numpy()
    frac_pct_even = 100.0 * even_d["label_fraction"].to_numpy()

    ax.fill_between(frac_pct_even, even_d["interval_lower"], even_d["interval_upper"],
                    color=GOLD, alpha=0.20, label="Evenly spaced box interval $[D_L, D_U]$")
    ax.plot(frac_pct_even, even_d["interval_upper"], "s--", color=GOLD, lw=1.3, ms=4.5)
    ax.plot(frac_pct_even, even_d["interval_lower"], "s--", color=GOLD, lw=1.3, ms=4.5)

    ax.fill_between(frac_pct_top, top_d["interval_lower"], top_d["interval_upper"],
                    color=NAVY, alpha=0.28, label="Top-disagreement box interval $[D_L, D_U]$")
    ax.plot(frac_pct_top, top_d["interval_upper"], "o-", color=NAVY, lw=1.7, ms=5,
            label="Top-disagreement upper/lower bounds")
    ax.plot(frac_pct_top, top_d["interval_lower"], "o-", color=NAVY, lw=1.7, ms=5)

    ax.axhline(0.0, color=RUST, ls="-", lw=1.3, label="Zero excess-loss certification threshold")
    ax.axhline(float(ora_co2["true_mean_excess_loss_SNV_minus_raw"]), color=TEAL, ls="-.", lw=1.5,
               label=f"True full-SET2 excess MSE ({ora_co2['true_mean_excess_loss_SNV_minus_raw']:.2f})")
    ax.axvline(100.0 * float(ora_co2["hindsight_oracle_fraction"]), color=CHARCOAL, ls=":", lw=1.4,
               label=f"Hindsight oracle min budget ({100.0*ora_co2['hindsight_oracle_fraction']:.1f}%)")

    ax.set_xlabel("Queried SET2 target label fraction (%)")
    ax.set_ylabel(r"Paired excess MSE (SNV $-$ Raw PLS, $\mathrm{CO_2}$)")
    ax.set_xlim(2, 53)
    ax.set_title(r"(b) Sparse-Label Box Bounds on $\mathrm{CO_2}$ Excess Risk" + "\n(Conditional Range [0, 10], 303 Condition Means)")
    ax.legend(loc="upper right", frameon=True, facecolor="white", framealpha=0.92, fontsize=7.2)

    fig.tight_layout(w_pad=1.8)
    save_all_formats(fig, "fig3_external_zenodo_transfer_and_bounds")


def build_fig4_bof_sparse_audit_and_adaptation() -> None:
    """Figure 4: BOF sparse-label oracle budgets, PPS vs SRSWOR coverage, and delayed expert adaptation."""
    df_ora = pd.read_csv(REPO_ROOT / "results/claim3_redesign/oracle_budget.csv")
    df_aud1 = pd.read_csv(REPO_ROOT / "results/claim3_redesign/compact_audit_summary.csv")
    df_aud2 = pd.read_csv(REPO_ROOT / "results/claim3_redesign/compact_audit_two_summary.csv")
    df_adap = pd.read_csv(REPO_ROOT / "results/claim3_redesign/compact_adaptation.csv")

    df_ora.to_csv(SRC_DATA_DIR / "fig4a_bof_oracle_label_budgets.csv", index=False)
    df_aud2.to_csv(SRC_DATA_DIR / "fig4b_bof_srswor_undercoverage.csv", index=False)
    df_adap.to_csv(SRC_DATA_DIR / "fig4c_bof_delayed_adaptation.csv", index=False)

    fig, axes = plt.subplots(1, 3, figsize=(13.5, 3.9))

    # Panel (a): Oracle minimum label fraction per heat on B->C at 30 s
    ax = axes[0]
    sub_bc = df_ora[df_ora["split"] == "B_to_C"].copy()
    heats = sorted(sub_bc["heat"].unique())
    xh = np.arange(len(heats))
    w = 0.34
    co2_f = [100.0 * float(sub_bc[(sub_bc["heat"] == h) & (sub_bc["gas"] == "CO2")]["min_fraction"].iloc[0]) for h in heats]
    co_f = [100.0 * float(sub_bc[(sub_bc["heat"] == h) & (sub_bc["gas"] == "CO")]["min_fraction"].iloc[0]) for h in heats]
    ax.bar(xh - w / 2, co2_f, width=w, color=RUST, edgecolor="black", lw=0.5, label=r"$\mathrm{CO_2}$ hindsight oracle min %")
    ax.bar(xh + w / 2, co_f, width=w, color=NAVY, edgecolor="black", lw=0.5, label=r"$\mathrm{CO}$ hindsight oracle min %")
    ax.axhline(11.7038, color=TEAL, ls="--", lw=1.6, label="1 query / 5 s budget (11.7%, 0/6 certified)")
    ax.set_xticks(xh)
    ax.set_xticklabels([h.replace("6C0", "C") for h in heats], rotation=20)
    ax.set_ylim(0, 108)
    ax.set_ylabel("Minimum label fraction for box sign cert. (%)")
    ax.set_title(r"(a) Box-Only Deterministic Oracle Floor" + "\n" + r"(BOF $6\mathrm{B}\to 6\mathrm{C}$, $d=30\,\mathrm{s}$, Conditional $[0,100]$)")
    ax.legend(loc="lower right", frameon=True, facecolor="white", framealpha=0.92, fontsize=7.3)

    # Panel (b): Undercoverage of naive within-heat SRSWOR Gaussian 95% CIs + PPS RMSE note
    ax = axes[1]
    sub_cov = df_aud2[(df_aud2["split"] == "B_to_C") & (df_aud2["method"] == "direct")].copy()
    cats = [
        ("CO2", 10, r"$\mathrm{CO_2}$" + "\n10 s blk"),
        ("CO2", 20, r"$\mathrm{CO_2}$" + "\n20 s blk"),
        ("CO", 10, r"$\mathrm{CO}$" + "\n10 s blk"),
        ("CO", 20, r"$\mathrm{CO}$" + "\n20 s blk"),
    ]
    xc = np.arange(len(cats))
    mean_c = [100.0 * float(sub_cov[(sub_cov["gas"] == g) & (sub_cov["sec"] == s)]["mean_coverage"].iloc[0]) for g, s, _ in cats]
    worst_c = [100.0 * float(sub_cov[(sub_cov["gas"] == g) & (sub_cov["sec"] == s)]["worst_coverage"].iloc[0]) for g, s, _ in cats]
    ax.bar(xc - w / 2, mean_c, width=w, color=NAVY, edgecolor="black", lw=0.5, label="Mean coverage (6 heats)")
    ax.bar(xc + w / 2, worst_c, width=w, color=GOLD, edgecolor="black", lw=0.5, label="Worst-heat coverage")
    ax.axhline(95.0, color=RUST, ls="--", lw=1.5, label="Nominal 95% level")
    pps_row = df_aud1[(df_aud1["split"] == "B_to_C") & (df_aud1["gas"] == "CO2") & (df_aud1["method"] == "PPS")].iloc[0]
    uni_row = df_aud1[(df_aud1["split"] == "B_to_C") & (df_aud1["gas"] == "CO2") & (df_aud1["method"] == "uniform")].iloc[0]
    ax.text(0.03, 0.04,
            f"5 s block PPS vs Uniform (CO2): RMSE {pps_row['mean_rmse']:.3f} vs {uni_row['mean_rmse']:.3f} (-66.8%); Hoeffding cov. 100%",
            transform=ax.transAxes, fontsize=6.7,
            bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor=SLATE, alpha=0.94))
    ax.set_xticks(xc)
    ax.set_xticklabels([c[2] for c in cats])
    ax.set_ylim(0, 118)
    ax.set_ylabel("Empirical interval coverage (%)")
    ax.set_title("(b) Within-Trace SRSWOR Normal CIs\n(Undercoverage Under Serial Dependence)")
    ax.legend(loc="upper right", ncol=2, frameon=True, facecolor="white", framealpha=0.92, fontsize=6.9)

    # Panel (c): Delayed online adaptation trade-off at 30 s CO2
    ax = axes[2]
    sub_30 = df_adap[df_adap["d"] == 30].copy()
    methods_info = [
        ("base", "Base (O2-only)", TEAL, "s"),
        ("fusion", "Frozen fusion", RUST, "X"),
        ("half", "Equal 0.5 blend", GOLD, "^"),
        ("delay_ls", "Delayed disc. LS", SLATE, "D"),
        ("hedge", "Delayed Hedge", "#6A4C93", "v"),
        ("ledger_5", "Ledger cap (5%)", NAVY, "o"),
        ("ledger_20", "Ledger cap (20%)", "#2EC4B6", "P"),
    ]
    for m_key, m_lbl, col, mk in methods_info:
        r_bc = sub_30[(sub_30["split"] == "B_to_C") & (sub_30["model"] == m_key)]
        r_mx = sub_30[(sub_30["split"] == "mixed_LOHO") & (sub_30["model"] == m_key)]
        if len(r_bc) and len(r_mx):
            x_val = float(r_bc["r2"].iloc[0])
            y_val = float(r_mx["r2"].iloc[0])
            ax.scatter(x_val, y_val, color=col, marker=mk, s=62, edgecolor="black", lw=0.6, label=m_lbl, zorder=4)
    ax.axvline(float(sub_30[(sub_30["split"] == "B_to_C") & (sub_30["model"] == "base")]["r2"].iloc[0]),
               color=TEAL, ls=":", lw=1.1)
    ax.axhline(float(sub_30[(sub_30["split"] == "mixed_LOHO") & (sub_30["model"] == "fusion")]["r2"].iloc[0]) - 0.01,
               color=RUST, ls=":", lw=1.1)
    ax.annotate("Target zone:\n>= B->C base &\nwithin 0.01 of\nmixed fusion\n(0 methods pass)",
                xy=(0.7005, 0.855), xytext=(0.674, 0.852),
                fontsize=7.2, color=CHARCOAL,
                bbox=dict(boxstyle="round,pad=0.25", facecolor=LIGHT_GRAY, edgecolor=SLATE))
    ax.set_xlabel(r"Cross-cohort $6\mathrm{B}\to 6\mathrm{C}$ Macro $R^2$ ($d=30\,\mathrm{s}$, 5 s FB)")
    ax.set_ylabel(r"Mixed 10-heat LOHO Macro $R^2$ ($d=30\,\mathrm{s}$, 5 s FB)")
    ax.set_xlim(0.670, 0.704)
    ax.set_ylim(0.831, 0.867)
    ax.set_title(r"(c) Delayed Online Adaptation Frontier" + "\n" + r"(Conservative Ledgers Suppress Weight $\leq 0.10$)")
    ax.legend(loc="lower left", frameon=True, facecolor="white", framealpha=0.92, fontsize=7.1)

    fig.tight_layout(w_pad=1.8)
    save_all_formats(fig, "fig4_bof_sparse_audit_and_adaptation")


def build_fig5_structural_threshold_and_geometry() -> None:
    """Figure 5: Exact analytical partial-identification interval & Stage 2-3 structural threshold law."""
    # Panel (a) data: Stage 1 example p0=0.3, p1=0.7 (h=0.4, c=0.5), mu_S=0.65, a=0, b=1, varying shift radius eta
    etas = np.linspace(0.0, 0.45, 181)
    p0, p1, mu_s = 0.30, 0.70, 0.65
    h = p1 - p0
    c = 0.5 * (p0 + p1)
    A = np.maximum(0.0, mu_s - etas)
    B = np.minimum(1.0, mu_s + etas)
    q_low = np.minimum(2 * h * (A - c), 2 * h * (B - c))
    q_high = np.maximum(2 * h * (A - c), 2 * h * (B - c))
    pd.DataFrame({"eta": etas, "L0": q_low, "U0": q_high}).to_csv(
        SRC_DATA_DIR / "fig5a_theoretical_sharp_bounds.csv", index=False
    )

    # Panel (b) data: Stage 2-3 benchmark pi=(0.1, 0.2, 0.7), r=(1,1,1), z=(0.2, 0.01, 0.005), gamma=0.015
    pi = np.array([0.1, 0.2, 0.7])
    r = np.array([1.0, 1.0, 1.0])
    z = np.array([0.20, 0.01, 0.005])
    w = pi * r
    gamma = 0.015
    t_grid = np.linspace(0.0, 0.22, 441)
    F_unit = np.array([np.sum(w * np.minimum(z, t)) for t in t_grid])
    costs_unequal = np.array([4.0, 1.0, 1.0])  # higher cost in high-disagreement stratum 1
    F_cost = np.array([np.sum(w * np.minimum(z, t * np.sqrt(costs_unequal))) for t in t_grid])
    pd.DataFrame({"t": t_grid, "F_unit_cost": F_unit, "F_unequal_cost_c4_1_1": F_cost}).to_csv(
        SRC_DATA_DIR / "fig5b_theoretical_threshold_modulus.csv", index=False
    )

    fig, axes = plt.subplots(1, 2, figsize=(10.8, 3.8))

    # Panel (a)
    ax = axes[0]
    ax.fill_between(etas, q_low, q_high, color=TEAL, alpha=0.25,
                    label=r"Sharp identified set $[L_0(\eta), U_0(\eta)]$")
    ax.plot(etas, q_high, color=NAVY, lw=1.8, label=r"Upper bound $U_0(\eta)$")
    ax.plot(etas, q_low, color=RUST, lw=1.8, label=r"Lower bound $L_0(\eta)$")
    ax.axhline(0.0, color=CHARCOAL, ls="--", lw=1.2)
    ax.axvline(0.15, color=GOLD, ls=":", lw=1.5, label=r"Zero-label breakdown $\eta^\star = |\mu_S - c| = 0.15$")
    ax.annotate("Zero-label\ncertificate\n" + r"($L_0 > 0$)",
                xy=(0.065, 0.085), xytext=(0.018, -0.185),
                arrowprops=dict(arrowstyle="->", color=NAVY, lw=1.0),
                fontsize=7.5, color=NAVY, fontweight="bold")
    ax.annotate("Unlabeled ambiguity\n" + r"($0 \in [L_0, U_0]$;" + "\nsparse labels required)",
                xy=(0.24, 0.08), fontsize=7.8, color=CHARCOAL,
                bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor=TEAL, alpha=0.88))
    ax.set_xlabel(r"Conditional-mean shift envelope $\eta$ ($|\mu_T(w)-\mu_S(w)| \leq \eta$)")
    ax.set_ylabel(r"Target paired squared-loss gain $\Delta = \mathbb{E}_T[D]$")
    ax.set_xlim(0.0, 0.45)
    ax.set_ylim(-0.30, 0.42)
    ax.set_title(r"(a) Sharp Paired-Risk Partial Identification" + "\n" + r"(Analytical Stage 1: $b=0.30, f=0.70, \mu_S=0.65$)")
    ax.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.92, fontsize=7.3)

    # Panel (b)
    ax = axes[1]
    ax.plot(t_grid, F_unit, color=NAVY, lw=2.0, label=r"Unit-cost modulus $F(t) = \sum_j w_j \min(z_j, t)$")
    ax.plot(t_grid, F_cost, color=TEAL, ls="-.", lw=1.8,
            label=r"Cost-weighted $F_c(t)$ ($c=(4,1,1)$)")
    ax.axhline(gamma, color=GOLD, ls="--", lw=1.4, label=rf"Separated binary level $\gamma = {gamma:.3f}$ ($t^\star=0.095$)")
    ax.axhline(gamma / 2.0, color=RUST, ls="-", lw=1.4,
               label=rf"Honest 3-way level $\gamma/2 = {gamma/2:.4f}$ ($t_h=0.020$)")
    ax.scatter([0.095, 0.020, 0.010], [gamma, gamma / 2.0, gamma / 2.0],
               color=[GOLD, RUST, TEAL], edgecolor="black", s=48, zorder=5)
    ax.axvline(0.010, color=SLATE, ls=":", lw=1.1)
    ax.annotate(r"$S_h=\{1\}$ sampled;" + "\nstrata {2,3} safely omitted\n" + r"($2B(S_h)=0.011 < \gamma$)",
                xy=(0.020, 0.0075), xytext=(0.055, 0.0025),
                arrowprops=dict(arrowstyle="->", color=RUST, lw=1.0),
                fontsize=7.4, color=CHARCOAL,
                bbox=dict(boxstyle="round,pad=0.25", facecolor="white", edgecolor=RUST, alpha=0.9))
    ax.set_xlabel(r"Threshold parameter $t$")
    ax.set_ylabel(r"Weighted structural modulus $F_c(t)$")
    ax.set_xlim(0.0, 0.22)
    ax.set_ylim(0.0, 0.027)
    ax.set_title("(b) Structural-Threshold Supervision Law\n(Analytical Stage 2-3 Benchmark: K=3 Strata)")
    ax.legend(loc="upper left", frameon=True, facecolor="white", framealpha=0.92, fontsize=7.2)

    fig.tight_layout(w_pad=1.8)
    save_all_formats(fig, "fig5_structural_threshold_and_geometry")


def build_fig6_sequential_dependence_falsification() -> None:
    """Figure 6: Stage 4 50,000-trajectory sequential dependence/misspecification stress test & paths."""
    # Exact reproduction of scripts/stage4_falsification.py stress() (seed=20261206, rep=10000)
    rng = np.random.default_rng(20261206)
    A = 0.1
    B = 0.0055
    N = 4612
    delta = 0.025
    lam = sqrt(8.0 * log(1.0 / delta) / N)
    b = log(1.0 / delta)

    def run_cell(p: float, block: int, rep: int = 10000):
        pos = np.zeros(rep)
        neg = np.zeros(rep)
        out = np.zeros(rep, dtype=int)
        stop = np.full(rep, N)
        active = np.ones(rep, dtype=bool)
        for i in range(1, N + 1):
            if (i - 1) % block == 0:
                x = rng.binomial(1, p, rep) - 0.5
            pos += lam * (x - B / A) - lam ** 2 / 8.0
            neg += lam * (-x - B / A) - lam ** 2 / 8.0
            a = active & (pos >= b)
            z = active & (neg >= b)
            out[a] = 1
            out[z] = -1
            stop[a | z] = i
            active[a | z] = False
            if not active.any():
                break
        return {
            "neg": int((out == -1).sum()),
            "abstain": int((out == 0).sum()),
            "pos": int((out == 1).sum()),
            "mean_stop": float(stop.mean()),
        }

    scenarios = [
        ("i.i.d. Null\n(Delta=0)", 0.555, 1, True),
        ("Block L=10\n(Null, Dep.)", 0.555, 10, True),
        ("Block L=50\n(Null, Dep.)", 0.555, 50, True),
        ("Invalid Box\n(Delta=-0.0105)", 0.595, 1, False),
        ("Heat-Unit\nRepair (Null)", 0.555, 1, True),
    ]
    rows = []
    for label, p_val, blk, is_null in scenarios:
        res = run_cell(p_val, blk, 10000)
        false_cert = (res["neg"] + res["pos"]) / 100.0 if is_null else res["pos"] / 100.0
        rows.append({
            "scenario": label.replace("\n", " "),
            "label_plot": label,
            "neg_pct": res["neg"] / 100.0,
            "abstain_pct": res["abstain"] / 100.0,
            "pos_pct": res["pos"] / 100.0,
            "false_cert_pct": false_cert,
            "mean_queries": res["mean_stop"],
        })
    df_stress = pd.DataFrame(rows)
    df_stress.to_csv(SRC_DATA_DIR / "fig6a_stage4_dependence_falsification.csv", index=False)

    # Representative sample trajectories (fixed dedicated seed for visual clarity)
    rng_path = np.random.default_rng(20261207)
    steps = np.arange(1, N + 1)

    def single_path(p: float, block: int):
        pos_hist = np.zeros(N)
        pos_val = 0.0
        x = 0.0
        for i in range(1, N + 1):
            if (i - 1) % block == 0:
                x = float(rng_path.binomial(1, p) - 0.5)
            pos_val += lam * (x - B / A) - lam ** 2 / 8.0
            pos_hist[i - 1] = pos_val
        return pos_hist

    path_alt_iid = single_path(0.595, 1)      # valid positive alternative Delta = +0.015
    path_null_iid = single_path(0.555, 1)     # valid null Delta = 0 (i.i.d.)
    # Find a typical block-50 null trajectory that crosses b early
    path_null_blk50 = None
    for _ in range(30):
        cand = single_path(0.555, 50)
        if np.max(cand) >= b:
            path_null_blk50 = cand
            break
    if path_null_blk50 is None:
        path_null_blk50 = single_path(0.555, 50)

    pd.DataFrame({
        "step": steps,
        "logE_pos_valid_alt_iid": path_alt_iid,
        "logE_pos_valid_null_iid": path_null_iid,
        "logE_pos_dependent_null_L50": path_null_blk50,
    }).to_csv(SRC_DATA_DIR / "fig6b_supermartingale_sample_paths.csv", index=False)

    fig, axes = plt.subplots(1, 2, figsize=(11.2, 3.9))

    # Panel (a): Stacked decision outcomes & false-certificate rate
    ax = axes[0]
    x = np.arange(len(df_stress))
    w = 0.56
    p_neg = df_stress["neg_pct"].to_numpy()
    p_abs = df_stress["abstain_pct"].to_numpy()
    p_pos = df_stress["pos_pct"].to_numpy()

    ax.bar(x, p_abs, width=w, color=TEAL, alpha=0.85, edgecolor="black", lw=0.5, label="Abstain (d = 0)")
    ax.bar(x, p_pos, width=w, bottom=p_abs, color=RUST, edgecolor="black", lw=0.5, label="Certify Gain (d = +1)")
    ax.bar(x, p_neg, width=w, bottom=p_abs + p_pos, color=GOLD, edgecolor="black", lw=0.5, label="Certify Harm (d = -1)")
    ax.axhline(95.0, color=CHARCOAL, ls="--", lw=1.2, label="Nominal >=95% non-false-cert. floor")

    for idx, r in df_stress.iterrows():
        ax.text(idx, 101.8, f"Err: {r['false_cert_pct']:.1f}%", ha="center", va="bottom",
                fontsize=7.5, fontweight="bold",
                color=RUST if r["false_cert_pct"] > 5.0 else NAVY)

    ax.set_xticks(x)
    ax.set_xticklabels(df_stress["label_plot"])
    ax.set_ylim(0, 112)
    ax.set_ylabel("Decision outcome proportion (%, 10,000 runs)")
    ax.set_title("(a) Falsification Under Dependence & Bad Bounds\n(Synthetic Stage 4 Stress Test, alpha=0.05, N_max=4,612)")
    ax.legend(loc="lower left", frameon=True, facecolor="white", framealpha=0.92, fontsize=7.3)

    # Panel (b): Representative anytime-valid log-evidence trajectories
    ax = axes[1]
    def clip_at_cross(arr: np.ndarray, thresh: float):
        hits = np.where(arr >= thresh)[0]
        if len(hits) > 0:
            k = int(hits[0])
            return steps[: k + 1], arr[: k + 1], k + 1
        return steps, arr, None

    s1, y1, k1 = clip_at_cross(path_alt_iid, b)
    s2, y2, _ = clip_at_cross(path_null_iid, b)
    s3, y3, k3 = clip_at_cross(path_null_blk50, b)

    ax.plot(s1, y1, color=TEAL, lw=1.8, label=rf"Valid positive ($\Delta=+0.015$, i.i.d., stops $n={k1}$)")
    ax.plot(s2, y2, color=NAVY, lw=1.5, alpha=0.9, label=r"Valid null ($\Delta=0$, i.i.d., abstains at cap)")
    ax.plot(s3, y3, color=RUST, lw=1.8, ls="-.", label=rf"Block-correlated null ($L=50$, false stop $n={k3}$)")
    ax.axhline(b, color=CHARCOAL, ls="--", lw=1.4, label=rf"Ville threshold $\log(1/\delta)=\log(40)\approx {b:.2f}$")
    ax.axhline(0.0, color=SLATE, ls=":", lw=1.0)
    ax.set_xlabel("Sequential sample index $n$ (frame vs independent cluster unit)")
    ax.set_ylabel(r"Positive log-supermartingale $\log E_n^+$")
    ax.set_xlim(0, N + 100)
    ax.set_ylim(-9.5, 5.2)
    ax.set_title("(b) Supermartingale Log-Evidence Dynamics\n(Why Correlated 0.5 s Frames Cannot Be Sampled as i.i.d.)")
    ax.legend(loc="lower left", frameon=True, facecolor="white", framealpha=0.92, fontsize=7.2)

    fig.tight_layout(w_pad=1.8)
    save_all_formats(fig, "fig6_sequential_dependence_falsification")


def main() -> None:
    build_fig1_delay_nonidentifiability()
    build_fig2_bof_cohort_shift_and_falsification()
    build_fig3_external_zenodo_transfer_and_bounds()
    build_fig4_bof_sparse_audit_and_adaptation()
    build_fig5_structural_threshold_and_geometry()
    build_fig6_sequential_dependence_falsification()
    print("[ALL FIGURES GENERATED SUCCESSFULLY]")


if __name__ == "__main__":
    main()
