# Matched composition primary results (2026-12-08)
Protocol f788a070ea539ab1d7ec9238df2a921157f706c1. Historical archive SHA256 cb662ce5ea17c247d0733ec8a4245fec37abf82d823a0ddc08597b300d95a727. Ten heats, 12449 scoring frames. Actual raw-data computation used pyxlsb 1.0.10, Python 3.13.5, NumPy 2.3.5, SciPy 1.17.0, sklearn 1.8.0, pandas 2.2.3. Reconstructed only causal process features from original claim2_matched prepare/run equations; no offline gas smoothing. Process prefix and frozen augmented prediction prefix checks passed, as did D=2A-Q accounting and uniqueness of 7680 primary unit records. pyxlsb replaced unavailable Calamine. Historical fixed-hold Ridge-SNV replication: BC CO -17.421986 -> -10.324074; BC CO2 0.566083 -> -12.763463; CB CO 0.421320 -> -29.430983; CB CO2 1.699704 -> -0.152918. CB Ridge-grid CO2 fixed-hold 1.021659 -> 1.097383. All match prior scientific adjudication to 3 decimals. LOHO overlap audit not yet completed.

## Completed equal-row primary cells, no selection of favorable splits
BC: 2 of 3 training heats for each of 4 fixed validation heats, 12 train-validation combinations; 1192 training rows per fit. CB: 3 of 5 for each of 6 validation heats, 60 combinations; 1836 rows per fit. All opposite-domain heats always target-scored. 2 model families x 5 fixed preprocessing x 2 gases. One group means direction/validation/model/preprocessing/gas, fixed k. 'Switch' requires at least one strictly source-positive combination with target-positive and one strictly source-positive combination with target-negative gain in the same group. Source validation one heat; target means equally weight heats. All counts are correlated descriptive finite-archive comparisons, not independent sample sizes or population failure probabilities.

| Direction | pairs | groups | source positive pairs | reversal | retained | switch groups |
|---|---:|---:|---:|---:|---:|---:|
| BC | 240 | 80 | 34 | 25 | 9 | 2 |
| CB | 1200 | 120 | 613 | 471 | 142 | 55 |
| Total | 1440 | 200 | 647 | 496 | 151 | 57 |

| direction | model | gas | source positive | reversal | retained | switch |
|---|---|---|---:|---:|---:|---:|
| BC | PLS | CO | 6 | 6 | 0 | 0 |
| BC | PLS | CO2 | 0 | 0 | 0 | 0 |
| BC | Ridge | CO | 15 | 6 | 9 | 2 |
| BC | Ridge | CO2 | 13 | 13 | 0 | 0 |
| CB | PLS | CO | 80 | 74 | 6 | 6 |
| CB | PLS | CO2 | 163 | 108 | 55 | 18 |
| CB | Ridge | CO | 153 | 135 | 18 | 12 |
| CB | Ridge | CO2 | 217 | 154 | 63 | 19 |

## Concrete controlled example (descriptive, selected after fitting)
BC, held out 6B03271, Ridge grid, CO. Train 6B03205+6B03270: DS=47.777251, DT=20.712494, AT=44.148340, QT=67.584185. Train 6B03206+6B03270: DS=8.336412, DT=-685.748685, AT=122.019594, QT=929.787872. Both 1192 train rows and same source validation and target panel. The negative target gain here is energy-dominated despite positive target alignment. Similar raw and masked-grid results are not independent confirmations. Unlike the previously reported negative alignment candidate, this example suggests more than one failure mechanism; target-label-based diagnostic only. CB Ridge-grid CO2 has within-group switches for validation heats 6C02060, 6C02107 and 6C02108, but not for the other three. All retained and source-nonpositive results are preserved in the local research bundle.

## Evidence gate
Fixed heat count and row count do not eliminate descriptive composition sensitivity; this rules out sample count alone as explanation of these specific comparisons. Does not establish causal hardware effects, population reversal rate, confirmatory inference or predictive novelty. Exact all-row and other k sensitivity and LOHO overlap audit still incomplete because full run timed out; primary equal-row cells were completed via checkpointed sequential execution. No independent industrial validation. No new theorem claim. Prior negative gate E remains in force for cross-industrial universality; Q2 readiness not established.

## Artifacts and next task
Actual execution source, replay driver, unit/pair/group CSVs, historical hold check and environment manifest are in the separately delivered BOF_Matched_Composition_Primary.zip; this commit records the results and hash ledger only, not the raw CSV or source attachment.
- run.py SHA256 dc5921c69f3494a18d1175f7efdc0a9166ef7dbac464d7a56b653f77448a01f6
- primary_units.csv SHA256 daee0e483d6df1c715fdcb29d315d01c4965db7dde7d84460ea35cb4b43988fa
- primary_pairs.csv SHA256 8876172ea4a8a3b4a2e10d552b638db1b68ed9ec7b07d94b96fa0280159a4c23
- primary_groups.csv SHA256 5ba940234fd86be9405a2f26f5822804a9d891369f8d39a2406d233b13ba6512

Next: finish all-row/common-k and size sensitivities; qualify an independent industrial dataset before looking at gains. NASA Milling Wear (https://data.nasa.gov/dataset/milling-wear) candidate: real materials and settings, multiple sensors, intermittent flank-wear reference, 16 cases (independent unit and label completeness still need verification), baseline process/current vs added vibration/AE candidate. Scientific Data 2025 14-tool life-cycle dataset https://doi.org/10.1038/s41597-025-04923-y and cross-machine dataset https://doi.org/10.1016/j.dib.2023.109629 (verify DOI before using; use stable article URL https://www.sciencedirect.com/science/article/pii/S2352340923006741) are leads, not qualified evidence. Source selection and negative transfer are established, e.g. https://doi.org/10.1021/acs.iecr.5c05144. Ben-David et al. (2010) https://proceedings.mlr.press/v9/david10a.html limits unlabeled target guarantees; do not call the basic non-identification observation a novel contribution. Keep active research narrowly scoped.
