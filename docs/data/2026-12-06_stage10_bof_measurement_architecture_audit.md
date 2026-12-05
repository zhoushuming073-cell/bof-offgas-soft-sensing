# Stage 10 — Measurement-architecture audit of the uploaded BOF files

Date: 2026-12-06  
Source inspected: user-provided Data.zip, the industrial-hall multi-sensor CSV, and the Zenodo flame-spectra archive. Raw files are not copied into this repository.  
Status: inventory and design-feasibility audit only; no predictive modeling or BOF validation performed in this step.

## 1. BOF workbook inventory

The ten workbooks in Data.zip each contain one heat-specific sheet. Conversion to CSV was performed for inspection; the original binary workbooks were not modified.

| Heat ID | Rows | Columns |
|---|---:|---:|
| 6B03205 | 1,479 | 2,051 |
| 6B03206 | 1,311 | 2,051 |
| 6B03270 | 1,413 | 2,051 |
| 6B03271 | 1,420 | 2,051 |
| 6C02057 | 775 | 2,051 |
| 6C02058 | 1,343 | 2,051 |
| 6C02059 | 1,555 | 2,051 |
| 6C02060 | 1,373 | 2,051 |
| 6C02107 | 1,459 | 2,051 |
| 6C02108 | 1,461 | 2,051 |
| **Total** | **13,589** | — |

The 2,051 columns are: sequence index; 2,047 wavelength channels; cumulative oxygen consumption; CO2 concentration; CO concentration. The three process/target columns have no missing values in the inspected exports, and sequence indices are consecutive from 1 to the final row in each heat.

The workbook headers do not provide explicit units for cumulative oxygen consumption, CO2 or CO. The labels are retained as recorded; no units are inferred.

## 2. Wavelength-grid discrepancy

The first four 6B heats share one wavelength grid; the six 6C heats share another:
- 6B: 2,047 channels, 340.535–1,027.963, median spacing 0.3385.
- 6C: 2,047 channels, 339.390–1,023.303, median spacing 0.3370.

The grids are not identical. The reason is not documented. It could reflect instrument configuration, wavelength calibration, acquisition setup or a different campaign; the heat-ID prefix alone does not establish device identity. Cross-group modeling requires a documented calibration map or a prespecified common-grid resampling procedure, with interpolation uncertainty assessed. Do not silently treat channel index k as the same wavelength across both groups.

## 3. Within-heat dependence and effective sampling unit

The row sequence is ordered but no timestamp or sampling interval is present. Lag-one correlations within individual heats are extremely high:
- CO concentration: approximately 0.998–1.000;
- CO2 concentration: approximately 0.994–1.000;
- cumulative oxygen consumption: approximately 1.000;
- row-wise mean spectral intensity: approximately 0.453–0.771.

Cumulative oxygen consumption is nondecreasing in every inspected heat. This supports treating it as an ordered process-state variable, but does not establish its units or make it an independent calibration reference.

These diagnostics rule out treating 13,589 rows as independent experimental units. The primary resampling and train/test split unit must be the whole heat, with campaign/device clustering considered once metadata is obtained. Ten heats remain a very small number of independent clusters. A nominal row-level sample size would substantially overstate information.

## 4. Mapping to the Stage 9 observation model

The current files provide:
- **Spectral predictor X:** 2,047 channels per row.
- **Candidate outcome Y:** CO concentration, with CO2 as a second recorded gas outcome.
- **Process covariate:** cumulative oxygen consumption.
- **Sequence:** within-heat row order.

They do **not** explicitly provide:
- **V:** no explicit gold-standard structural-failure / transfer-restriction label. However, an exact *narrow sensor-quality proxy* can be derived from ADC saturation; see Section 8.
- **C:** an independently documented calibration reference whose conditional expectation is known to equal the structural center m on the same scale as the conditional risk mean;
- timestamps proving that spectrum, oxygen consumption, CO2 and CO were physically acquired synchronously rather than joined by sequence after acquisition.

CO2 and cumulative oxygen consumption are not automatically valid C variables. They are additional process/gas measurements. They may become candidate calibration covariates only after the physical measurement equation, units, timing and relation to the conditional BOF prediction error are documented. Thresholding the same model's residuals to manufacture V would create a circular audit unless the flag is independently validated and generated with appropriate cross-fitting.

The paired loss difference D is also not a raw column. It is computed after freezing two predictors and obtaining both predictions against the same observed CO target:
\[
D_{h,t}=(Y_{h,t}-\hat Y_{0,h,t})^2-(Y_{h,t}-\hat Y_{1,h,t})^2.
\]
This requires held-out heats and leakage-safe prediction generation. It cannot be computed from labels alone.

## 5. Feasibility of the three acquisition schemes

| Scheme | What the current files support | Missing condition |
|---|---|---|
| Separate C / V / D | C, spectrum and CO/CO2/O2 fields exist as separate or derived streams | Separate unpaired C/V/D streams cannot validate the V-D dependence; C is not yet defined by a validated measurement equation |
| CO risk label also audits | A narrow V_sat flag can be computed from each spectrum row, and D can be computed from the CO label after frozen predictions; they are co-indexed by heat/sequence | Physical synchronization is unverified; this only audits ADC saturation, not general structural failure; a separate valid C calibration stream is still needed |
| One C/V/D bundle | Spectrum, process variables and gas labels are co-listed by row | No validated same-scale C reference is present; row co-location alone does not prove one physical acquisition bundle |

Therefore the current BOF data cannot yet identify the full three-channel C/V/D acquisition architecture. They may support Scheme II for the narrowly defined ADC-saturation flag V_sat paired with D, conditional on validating the sequence-to-time alignment and using held-out heat predictions. They do not support the broader structural-audit guarantee or a full CVD bundle until a same-scale calibration reference C and physical acquisition timing are documented.

## 6. Other uploaded datasets

The industrial-hall CSV contains 23 columns, including room CO2, H2, VOC, particulate measurements, CO, temperature, humidity, fire/nuisance/anomaly labels and sensor identifiers. It is a different physical domain and is not a BOF structural-failure label.

The Zenodo flame archive contains flame spectra and associated experiment files, but it is not paired to the ten BOF heats or their process/analyzer measurements. It may support an external method stress test, not BOF validation or cross-device replication.

## 7. Consequences for the joint-information model

1. Retain the general action-level KL formulation. The only directly observable candidate V is V_sat, an exact ADC-censoring flag; it supports a narrow saturation-conditioned question, not a generic transfer-failure claim.
2. Scheme II can pair V_sat with D on the same heat/sequence row once frozen predictors are evaluated against the CO label. This pairing is still conditional on the unresolved physical timebase and acquisition synchronization.
3. C remains unidentified. Neither CO2 nor cumulative oxygen consumption can be renamed as a same-scale calibration reference without a validated measurement equation and unit conversion.
4. Scheme III requires an actual acquisition workflow returning C, V and the CO risk label from the same experimental unit. A spreadsheet row alone does not prove this.
5. If saturation is too sparse or not the scientifically relevant violation, narrow the objective to sign-only/risk-only certification or obtain a separately adjudicated structural flag. Do not claim broad structural-validity certification.
5. For predictive experiments, split by whole heat, use nested tuning within training heats, and report heat-level uncertainty. Do not use random row splits as the primary generalization estimate.
6. Obtain units, timestamps, analyzer identity, optical instrument identity, heat/campaign metadata, gas-sampling lag and synchronization protocol before estimating action costs or cross-group transfer.

## 8. Decision

**Measurement architecture status: BLOCKED for the full C/V/D structural-audit objective.**

The data provide a promising paired spectral–process–gas record, but not the gold-standard structure-failure variable or validated calibration reference required by the current theory. The immediate empirical route is a heat-held-out CO soft-sensing study with the two wavelength-grid families handled explicitly. The full three-channel certification paper must wait for paired V/C acquisition metadata or be narrowed to a different, identifiable estimand.

No raw data were uploaded to GitHub. No claims of device identity, physical synchrony, measurement units, independence across heats, or SCI readiness are made.


## 8. Refinement: a directly observable but narrow candidate audit flag

A raw spectral ADC clipping flag can be constructed without a learned model:
\[
V^{sat}_{h,t}=\mathbf 1\{\max_{k=1,\ldots,2047}X_{h,t,k}\ge65,535\}.
\]
A direct scan of the converted workbook exports found 14,805 spectral cells at the 16-bit ceiling, concentrated in 92 rows across eight heats (0.677% of all rows). Per-heat saturated rows were: 6B03206=1, 6B03271=1, 6C02057=12, 6C02058=40, 6C02059=7, 6C02060=5, 6C02107=15, 6C02108=11; 6B03205 and 6B03270 had none. This agrees with the repository's existing unresolved-issues audit of 14,805 clipped cells and its warning that 432 persistently saturated core cells lack clean local neighbors.

This flag is exact for *observed ADC clipping*, but it is not a gold-standard label for every kind of structural transfer failure or natural spectral artifact. It can instantiate V only after narrowing the scientific claim to a saturation-conditioned risk restriction. Saturated rows are sparse and clustered in only eight heats; the count 92 must not be treated as 92 independent units. Their positions are concentrated toward later within-heat sequence regions in several heats, so saturation is potentially confounded with blow stage and cumulative oxygen state. A comparison of CO means by saturation status is descriptive only and cannot establish a causal effect.

With two frozen predictors and a held-out CO label, D_{h,t} can be computed on the same row as V_sat. Thus the current archive can support a **paired VD audit for the narrow ADC-saturation event** in principle. It does not yet support a broad physical-structure audit. C remains unresolved: neither CO2 nor cumulative oxygen consumption is a valid calibration reference for E[D|V=0] merely because it is present in the workbook. A same-scale measurement equation and physical units are required.

## 9. Reconciliation with existing repository audits

The current repository already contains substantial work that must not be duplicated:
- reference/competition/UNRESOLVED_ISSUES.md documents the scenario-dependent timebase reconstruction, unresolved exact wall-clock times for 6C02057, gas-channel unit ambiguity, ADC clipping and unlabelled natural spikes.
- experiments/claim2_matched/README.md records fixed-horizon and leave-one-heat-out matched comparisons.
- results/claim3_redesign/VERDICT.md retains a negative verdict on a validated accuracy-improving core algorithm and documents partial identification, sparse feedback and randomized paired risk-audit experiments on the same ten heats.
- docs/theory/2026-12-06_stage8_finite_sample_efficiency.md contains the latest synthetic finite-sample evidence-efficiency comparisons.

The uploaded Data.zip SHA-256 is cb662ce5ea17c247d0733ec8a4245fec37abf82d823a0ddc08597b300d95a727, matching the corrected archive hash pinned in research_data/ORIGINAL_DATA_ACCESS.md. The next empirical analysis must reuse the existing frozen predictions and audits where valid, not rerun model selection on the same ten heats and describe it as independent validation.
