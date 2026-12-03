# External validation round 1 — BOF soft-sensing research

**Date:** 2026-12-03  
**Branch:** true-or-F  
**Scope:** two public, non-BOF datasets. These tests assess transferable methods and failure modes; they do not constitute new BOF-heats validation.

## Executive decision

The datasets provide useful external methodological evidence, but they do not confirm the three BOF claims as industrial facts.

1. A high cross-correlation peak can be misleading when a shared slow component dominates both observed signals. First-difference and AR(1)-prewhitened CCF recovered injected delays much more reliably in this controlled stress test.
2. Raw spectral regression transferred poorly from flame dataset SET1 to SET2, especially for the CO2-composition target. Per-spectrum SNV preprocessing, selected only by grouped SET1 CV, substantially improved SET2 performance. This indicates acquisition-condition sensitivity and a simple mitigation—not cross-spectrometer proof or BOF negative-transfer proof.
3. Box-bounded partial-identification intervals covered the true SET2 risk difference in all tested sparse-label schedules. At 10% labels they did not certify which model was better. Disagreement sampling narrowed intervals but did not generally establish the sign. This validates the diagnostic implementation, not yet a novel theorem or delayed-feedback result.

**Decision:** continue methodological development conditionally. The decisive evidence must come from genuinely independent BOF heats with matched raw spectra, off-gas readings, oxygen records and timestamp provenance.

## 1. Dataset audit

### Mendeley industrial-hall sensor dataset

Source: Pascal V. (2024), Indoor Fire Dataset with Distributed Multi-Sensor Nodes (Industrial Hall), Mendeley Data, DOI https://doi.org/10.17632/yghykzm4km.1.

The supplied CSV contains 248,502 rows, 23 columns and 9 sensor nodes, spanning 2023-07-10 to 2023-07-13. Median within-node sampling interval is 10 seconds; 27 longer gaps are present. CO and CO2 values are present without missing measurements. Units are not documented in the CSV.

**File/record discrepancy:** the public record describes 18 columns and lists UV, but the supplied CSV has 23 columns and no UV column. We therefore did not perform a CO/CO2/UV analysis. Clarify this discrepancy with the data provider before relying on UV-related claims.

This is an indoor industrial-hall fire/nuisance experiment, not BOF. It contains no oxygen-lance flow, furnace-mouth spectrum, BOF off-gas flow or known physical transport-delay reference.

### Zenodo flame chemiluminescence spectra

Dataset DOI: https://doi.org/10.5281/zenodo.14733117. Associated paper: Real-time analysis of flame chemiluminescence spectra for equivalence ratio and gas composition using neural network approaches, Applications in Energy and Combustion Science 23 (2025), 100345, DOI https://doi.org/10.1016/j.jaecs.2025.100345.

The archive contains SET1 and SET2, each with 3,030 spectra, 1,024 wavelength channels (282.375–551.368 nm), 303 unique operating conditions and exactly 10 technical spectra per condition. The condition grids are identical. Targets are methane blend composition (0–100), CO2/inert-gas composition (0–10), and equivalence ratio phi (0.77–1.25).

The paper describes SET2 as acquired under slightly different gas-exit velocity and background-illumination conditions. This is an acquisition-condition transfer test. The source does not establish that the sets use different spectrometers; we do not call this cross-spectrometer validation.

No time series, BOF oxygen records or BOF off-gas readings are included.

## 2. Mendeley: known-delay injection stress test

For each sensor, continuous traces were segmented at timestamp gaps greater than 10.5 seconds. One 600-observation window was selected per usable segment for CO and CO2. Artificial delays of 10, 30, 60 and 90 seconds were injected. Additive AR(1) noise (0.3 or 0.6 source SD) and a shared slow component were varied. Four estimators were compared over a 0–120 second lag search: raw CCF, linear-detrended CCF, first-difference CCF and AR(1)-prewhitened CCF.

There were 9,088 method-trial rows (568 trials per method and common-mode amplitude). The shared component is an artificial stress factor, not a measured property of the hall or BOF.

| Shared slow component (source SD) | Raw CCF within ±10 s | Linear detrend | First difference | AR(1) prewhitening |
|---:|---:|---:|---:|---:|
| 0 | 100.0% | 100.0% | 100.0% | 100.0% |
| 1 | 99.8% | 99.8% | 100.0% | 100.0% |
| 5 | 81.0% | 80.8% | 99.8% | 100.0% |
| 10 | 53.5% | 53.7% | 99.8% | 99.6% |

At common-mode amplitude 10, raw CCF mean peak correlation remained 0.9968, although only 53.5% of estimates were within ±10 seconds. A high CCF peak alone is not evidence that the estimated lag equals physical transport delay.

**Boundary:** this demonstrates a methodological failure mode under a known injected delay and controlled confounding. It does not estimate a real physical delay, prove BOF has the same confounder, or prove structural non-identifiability in the plant.

## 3. Zenodo: spectral transfer from SET1 to SET2

All ten technical replicates of each condition were kept in the same fold. PLS complexity was selected by five-fold grouped CV on SET1 only; SET2 labels were not used for selection. Scores use 303 condition means, averaging ten spectra per condition.

| Model | SET1 CV R2: CH4 / CO2 / phi | SET2 R2: CH4 / CO2 / phi | SET2 MAE: CH4 / CO2 / phi |
|---|---|---|---|
| Raw PLS (40 components) | 0.932 / 0.834 / 0.942 | 0.472 / **−1.144** / 0.801 | 13.010 / 3.854 / 0.0486 |
| SNV PLS (20 components) | 0.973 / 0.949 / 0.964 | **0.933 / 0.768 / 0.914** | 4.420 / 1.065 / 0.0322 |

Condition-mean spectra were highly similar in shape: median paired Pearson correlation 0.9959, median cosine similarity 0.9981. Overall SET2/SET1 mean-intensity ratio was 0.9815.

Raw-spectrum CO2 transfer failed (negative R2), while per-spectrum SNV substantially improved transfer. This suggests sensitivity to spectral baseline/scaling and target response; it also shows a simple normalization can mitigate the issue. It does not show that all spectral fusion fails.

The paper reports second-dataset ANN MAEs of 4.6% for methane/hydrogen composition, 0.49% for inert-gas variation and 0.04 for phi. Our independent SNV-PLS baseline gives 4.42, 1.065 and 0.032. This is not a head-to-head replication: model and scoring protocol differ.

**Code reproducibility note:** the MAT arrays contain three target columns, but the supplied SecondSetPrediction.m uses sortrows(YVal,4), inconsistent with the loaded target array. It also reorders predictions after sorting both XVal and YVal, risking misalignment. The original ANN was not executed in MATLAB here; results are independent PLS baselines, not a reproduction of the authors' ANN.

**Boundary:** this is a flame-chemiluminescence acquisition-condition transfer test, not BOF and not a proven cross-spectrometer test.

## 4. Zenodo: sparse-label partial-identification test

The SET1-trained raw PLS and SNV PLS models were frozen. Raw PLS was the baseline and SNV PLS the candidate. Predictions were clipped to the SET1 experimental label envelope: CH4 [0,100], CO2 [0,10], phi [0.77,1.25]. These are conditional experimental bounds, not universal physical bounds.

We tested 5%, 10%, 20%, 30% and 50% label budgets with evenly spaced labels, 1,000 random schedules and top prediction-disagreement sampling. Full SET2 labels were used only for retrospective coverage auditing, not model fitting or selection.

Full SET2 mean excess loss (SNV minus raw; negative means SNV has lower MSE):
- CH4: −333.575
- CO2: −12.676
- phi: −0.003158

All computed box-based intervals contained the true full-set excess loss. At a 10% label budget, top-disagreement sampling reduced mean interval width versus random schedules by 26.6% (CH4), 17.9% (CO2) and 27.8% (phi). No random 10% schedule certified the sign; top-disagreement sampling also failed to certify the sign at 10%.

At 50% labels, top-disagreement sampling certified SNV's lower risk for CH4 and CO2, but not phi. Hindsight-oracle minimum label fractions for a negative-risk certificate were 34.3%, 24.8% and 53.5%, respectively. These oracle values use full realized labels to choose points and are not deployable policies; they are lower bounds for this fixed trace under the box-only certificate.

**Boundary:** this validates interval arithmetic and illustrates conservatism. SET2 has no temporal axis, so it is not a delayed-feedback test. The experts are two spectral regressors, not BOF process-only versus fusion models. It does not validate the full BOF point-3 claim.

## 5. Status of the three BOF directions

| Direction | What this round adds | What it does not establish |
|---|---|---|
| Point 1 — physical transport-delay identifiability | CCF can be biased by common slow components, even with a high peak. | No real BOF delay or independent BOF physical anchor was measured. |
| Point 2 — cross-domain spectral negative transfer | A separate flame dataset shows raw spectral regression can deteriorate under acquisition-condition shift; SNV helps. | No BOF process baseline, no proven spectrometer replacement, no confirmation of BOF negative-transfer magnitude. |
| Point 3 — sparse-label partial identification | A second dataset verifies interval coverage and quantifies when sparse labels cannot certify ranking. | No delay axis, no BOF process-vs-fusion comparison, no proof of theoretical novelty. |

These results justify keeping the three directions alive as research hypotheses and methodological contributions. They do not justify claiming all three BOF innovations are externally confirmed.

## 6. Next decisive experiment: new BOF heats

Before unblinding new heats, freeze the data manifest, eligibility rules, time convention, primary endpoint, model families, domain splits and practical effect thresholds. Obtain genuinely independent heats with:
- raw furnace-mouth spectra and spectrometer identity/calibration metadata;
- CO and CO2 analyzer readings, units, response characteristics and timestamps;
- oxygen-lance flow and cumulative oxygen records with clock provenance;
- ideally duct flow, pressure/temperature, geometry, or an independent tracer/step-response reference;
- heat IDs, steel grade, process-stage labels and campaign information;
- written permission for research use and publication of derived results.

Use the first 3–5 heats as a quarantined format/calibration pilot if they influence preprocessing. Aim for 30–50 additional heats across multiple campaigns/domains, but calculate the final target from heat-level variance and a prespecified practical effect. Do not treat 0.5-second frames as independent observations.

If the matched-size, held-out-heat cross-domain test fails, revise or stop point 2. If new physical anchors identify transport delay, narrow point 1's applicability. Point 3 needs defensible physical bounds that materially narrow intervals and comparisons against established active-testing/partial-identification baselines.

## 7. Reproduction and data integrity

Raw datasets are not committed. Place the two original downloads beside the scripts and run:
- python run_mendeley_lag.py
- python run_zenodo_transfer.py
- python run_zenodo_sparse_risk.py

Outputs are written to results/. Fixed seed: 20261203.

Input SHA-256:
- Mendeley CSV: b431b611a44e4282510bd53158aaa71512554481433d8f3a90f9475c17134839
- Zenodo ZIP: 925aa32cdb9ba8af7bef180b1ee0997f9f29e97b9c23a504c19463918c5828ca