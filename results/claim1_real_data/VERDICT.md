# Claim 1: real-data independent verification — 2026-12-03

Verdict: conditional structural non-identifiability supported; physical flow-delay law inconclusive; general mathematical novelty not established.

Raw corrected Data.zip SHA256 cb662ce5ea17c247d0733ec8a4245fec37abf82d823a0ddc08597b300d95a727 and all 10 individual XLSB hashes matched original manifest. 13,589 rows, 2,047 channels, 14,805 saturated values; H1 scoring domain count 12,449 per gas, not used in retrospective lag analysis. All 15 clock-specific spline fits succeeded.

Independent local Python implementation used archived fixed spline parameters, 2 Huber iterations, 2 s bins, 180 s windows, 60 s centered detrending and positive correlation over 0–90 s. Main nine-heat and H1 medians exactly match all 12 archival numbers. H2 used archived candidate clock generators with offline interpolation of empty 2 s bins (18,22,24,42). No H2 axes are recovered timestamps. Two gas channels remain recorded channel units.

New stage-adjusted regressions use 120 s windows/60 s step and full-dose progress, heat fixed effects, within-heat standardized flow and approximate cluster t intervals (H−1 df); this is NOT the original 75-window regression replay. All 12 intervals include zero. Stage windows use contiguous regimes at 3.5 m3/s, not original E1 segmentation. Main nine-heat and H1 results match; other configurations can differ. Circular-shift panels 4200 and empirical-noise injection panels 2400 rerun using seed 20261202, not byte-identical reproduction of archived panels. Circular shifts are conditional negative controls, not formal randomization inference. SNR is signal/noise standard-deviation ratio; injections at detrended 2 s signal layer.

Frequency diagnostic on oxygen vs gas: Welch 64-point segments/32 overlap, 0.015–0.10 Hz, coherence >=0.5, at least three bins. Only 2/20 heat-gas pairs meet threshold; phase slope descriptive only. No inference of true delay from low coherence.

Source code and all fold/panel CSVs are in the separately delivered claim1_real_verification.zip; only compact numerical evidence is committed here. No raw workbooks uploaded. No online prediction or prefix checks run, because this experiment is retrospective. Model symmetry requires translated latent histories compatible with all measurements and admissibility constraints. A known reaction law or independently calibrated upstream proxy may break symmetry. Statistical uncertainty and low SNR do not prove structural non-identifiability; proof requires equivalence class.
