# Figures and Reproducible Plotting Assets — Manuscript V0.1

All six manuscript figures are generated directly by [`generate_figures.py`](generate_figures.py) in vector PDF, vector SVG, and 300-DPI PNG formats, with exact plotted source tables archived in [`source_data/`](source_data/).

## Reproduction Command

From the repository root (`bof-offgas-soft-sensing` on `paper-production`):

```bash
python3 paper/figures/generate_figures.py
```

## Provenance and Evidence Tier of Each Figure

| Figure | Files | Evidence Tier | Primary Repository Source (`3da38a4` / `f6f524c`) |
| --- | --- | --- | --- |
| **Figure 1** | `fig1_delay_nonidentifiability.{pdf,svg,png}` | **(a)** Executed synthetic counterexample (`n=200`/SNR, seed `20261202`); **(b)** Historical 10-heat BOF cluster-regression audit (`H=9`–`10` heats); **(c)** Historical external non-BOF Mendeley known-delay stress test (`9,088` trials) | `results/claim1_identifiability/independent_simulation.json`; `results/claim1_real_data/regression_summary_rounded.csv`; `experiments/external_validation_round1/results/mendeley_known_lag_summary.csv` |
| **Figure 2** | `fig2_bof_cohort_shift_and_falsification.{pdf,svg,png}` | Historical 10-heat BOF metrological audit, symmetric-base falsification replay (`N=12,449` points/gas across `H=10` heats), and matched cross-cohort `6B->6C` vs `6C->6C` transfer audit | `results/claim1_real_data/data_audit_rounded.csv`; `results/falsification/exp1_summary.csv`; `results/claim2_matched/{paired_targets_A_CO2.csv,clock_control_B_to_C_CO2.csv}` |
| **Figure 3** | `fig3_external_zenodo_transfer_and_bounds.{pdf,svg,png}` | Historical external non-BOF methodological transfer and sparse-label box-bound audit on Zenodo flame chemiluminescence (`10.5281/zenodo.14733117`, `303` operating-condition means) | `experiments/external_validation_round1/results/{zenodo_external_metrics.csv,zenodo_source_group_cv.csv,zenodo_sparse_risk_intervals.csv,zenodo_sparse_risk_oracle_budget.csv}` |
| **Figure 4** | `fig4_bof_sparse_audit_and_adaptation.{pdf,svg,png}` | Historical 10-heat BOF fixed-trace deterministic box-certificate oracle floor (`d=30 s`, conditional range `[0,100]`), randomized block PPS vs SRSWOR Gaussian audit (`1,000` schedules/heat), and delayed online adaptation frontier | `results/claim3_redesign/{oracle_budget.csv,compact_audit_summary.csv,compact_audit_two_summary.csv,compact_adaptation.csv}` |
| **Figure 5** | `fig5_structural_threshold_and_geometry.{pdf,svg,png}` | **Analytical / Theoretical Visualization** of Stage 1 sharp paired squared-loss bounds and Stage 2–3 cost-weighted structural-threshold modulus $F_c(t)$ | `docs/theory/2026-12-06_stratified_risk_certification.md`; `docs/theory/2026-12-06_minimax_label_budget.md`; `docs/theory/2026-12-06_honest_risk_certification.md` |
| **Figure 6** | `fig6_sequential_dependence_falsification.{pdf,svg,png}` | **Executed Synthetic Monte Carlo Stress Test** reproducing the exact Stage 4 dependence and structural-misspecification falsification protocol (`10,000` trajectories/cell, seed `20261206`, `N_max=4,612`, `alpha=0.05`) | `scripts/stage4_falsification.py`; `docs/theory/2026-12-06_stage4_falsification_audit.md` |

## Scientific Integrity Notes

1. **No Raw Restricted Data Bundled:** `source_data/*.csv` stores only aggregated fold/summary statistics and synthetic analytical curves derived from tracked repository results; no restricted raw `.xlsb` workbooks are copied.
2. **Cluster Units vs. Frames:** BOF panels explicitly report whole heats (`H=10`, `4` in `6B` and `6` in `6C`) as the primary experimental clusters rather than `13,589` correlated `0.5 s` frames.
3. **Domain Boundaries:** External Mendeley (`10.17632/yghykzm4km.1`) and Zenodo (`10.5281/zenodo.14733117`) figures are explicitly labeled as non-BOF methodological stress tests.
