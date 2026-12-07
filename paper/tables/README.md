# Tables and Generation Materials — Manuscript V0.1

All six manuscript tables are generated directly by [`generate_tables.py`](generate_tables.py) in both machine-readable CSV (`.csv`) and editable LaTeX `booktabs` (`.tex`) formats.

## Reproduction Command

From the repository root (`bof-offgas-soft-sensing` on `paper-production`):

```bash
python3 paper/tables/generate_tables.py
```

## Table Inventory and Source Traceability

| Table | Files | Content | Repository Evidence Sources |
| --- | --- | --- | --- |
| **Table 1** | `tab1_prior_art_comparison.{csv,tex}` | Assumption-, estimand-, and guarantee-level comparison against closest BOF, partial-identification, active/PPI, and sequential testing literature | `docs/2026-12-07_industrial_assumptions_and_evidence_boundaries.md`; `literature/literature_index.csv`; `literature/claim3_redesign_addendum.csv`; `paper/references/Citation_Verification_Ledger.md` |
| **Table 2** | `tab2_bof_archive_audit.{csv,tex}` | Metrological inventory of the 10-heat BOF development archive (`13,589` rows, `2,047` channels, `6B`/`6C` wavelength grids, `14,805` saturated cells across `92` rows, zero-$\Delta\mathrm{O}_2$ fractions, `H1`/`H2` clocks) | `results/claim1_real_data/data_audit_rounded.csv`; `docs/data/2026-12-06_stage10_bof_measurement_architecture_audit.md`; `research_data/manifest.csv` |
| **Table 3** | `tab3_falsification_and_transfer.{csv,tex}` | Consolidated BOF evaluation and falsification summary: symmetric `fpcr` base ablation, `6C02057` leverage removal, matched `6B->6C` vs `6C->6C` transfer, and failed source-CV DRO (`V3.1`) | `results/falsification/{exp1_summary.csv,exp3_paired_significance.csv,exp4b_loso_summary.csv}`; `results/claim2_matched/{summary_CO2_open_selected.csv,clock_control_B_to_C_CO2.csv}`; `results/claim3_robustness/VERDICT.md` |
| **Table 4** | `tab4_external_method_stress.{csv,tex}` | External non-BOF methodological stress tests on Mendeley multi-sensor traces (`9,088` delay-injection trials) and Zenodo flame chemiluminescence (`SET1->SET2`, `303` conditions) | `experiments/external_validation_round1/results/{mendeley_known_lag_summary.csv,zenodo_external_metrics.csv,zenodo_sparse_risk_intervals.csv,zenodo_sparse_risk_oracle_budget.csv}` |
| **Table 5** | `tab5_sparse_audit_bof.{csv,tex}` | BOF fixed-trace deterministic box-certificate oracle label floors, randomized PPS vs uniform Hoeffding audits, and SRSWOR Gaussian undercoverage diagnostics | `results/claim3_redesign/{compact_budget_summary.csv,oracle_budget.csv,compact_audit_summary.csv,compact_audit_two_summary.csv}` |
| **Table 6** | `tab6_stage3_stage4_sequential.{csv,tex}` | Stage 3 (`3,000` runs/cell) and Stage 4 (`10,000` runs/cell) sequential three-way certification and temporal-dependence / box-misspecification falsification results | `docs/theory/2026-12-06_honest_risk_certification.md`; `docs/theory/2026-12-06_stage4_falsification_audit.md`; `scripts/stage4_falsification.py` |
