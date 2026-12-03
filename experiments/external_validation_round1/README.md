# External Validation Round 1

Two public non-BOF datasets were audited and used for exploratory method-transfer tests. They do not constitute independent BOF-heats validation.

## Inputs
Place the original Mendeley CSV and Zenodo ZIP beside the scripts. Raw data are intentionally not committed.

## Run
1. python run_mendeley_lag.py
2. python run_zenodo_transfer.py
3. python run_zenodo_sparse_risk.py

Outputs are written to results/. Fixed random seed: 20261203.

## Scripts
- run_mendeley_lag.py: injects known artificial delays into real CO/CO2 sensor traces and compares four CCF estimators under shared slow-trend stress.
- run_zenodo_transfer.py: selects PLS complexity using grouped SET1 cross-validation and evaluates on SET2 condition means.
- run_zenodo_sparse_risk.py: evaluates box-based partial-identification intervals and sparse label schedules on SET2.

See EXTERNAL_VALIDATION_REPORT.md for the full methods, results, limits and next BOF validation gate.