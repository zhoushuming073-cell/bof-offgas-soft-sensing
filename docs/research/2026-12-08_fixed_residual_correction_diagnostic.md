# Fixed-baseline residual correction mechanism diagnostic (2026-12-08)

Active topic only. Parent inspected: 36f2e184eb219a43a2958c8be779e7544ab7225d. Prior full matched-composition P0 complete, 6880 dependent comparisons, 3199 source-positive, 2489 reversals, 311 switching groups. This new retrospective controlled diagnostic isolates correction composition, not a matched-resource replacement or independent replication.

Protocol locked locally before computation. Original archive hash cb662ce5ea17c247d0733ec8a4245fec37abf82d823a0ddc08597b300d95a727. Rebuilt ten heats and 12449 score frames, causal 30 s horizon and 16 process features. Each source-validation stratum: fixed Ridge baseline (clipped [0,100]) and fixed spectral representation/standardization fit on all other source heats with equal frame counts; residual correction uses every 2-of-3 (BC) or 3-of-5 (CB) subset, equal heat weights, no intercept, lambda=.3, raw/grid/SNV/MSC/SG, both gases. Separate unconstrained linear correction and clipped deployed prediction. Held-out source and target outcomes only for scoring. Same target panel and equal heat weighting. Baseline uses more source heats than correction subset, and in-sample training residuals; not comparable as an equal-resource full-refit competitor.

|direction|correction|pairs|source positive|reversal|retained|switch groups|
|---|---|---:|---:|---:|---:|---:|
|BC|linear|120|38|35|3|0/40|
|CB|linear|600|389|292|97|22/60|
|BC|clipped|120|40|35|5|1/40|
|CB|clipped|600|406|286|120|27/60|

7680 unit rows, 1440 paired rows, 200 groups, 360 numerical checks. Source-positive linear reversal records: 249 with nonpositive target alignment, 78 with positive alignment and excessive energy. Clipping changes 44 target-positive classifications and 19 source-positive classifications among 720 corresponding comparisons. Counts dependent, not population frequencies. Illustrative post hoc CB CO2 SNV, held out 6C02058: train 6C02057/6C02059/6C02107 gives DS=.723562, DT=.175979, AT=.610336, QT=1.044692; replace last heat with 6C02108 gives DS=.211902, DT=-3.569811, AT=-.262559, QT=3.044694. Same baseline, representation, source validation and target panel. Original grid CO2 switch does not survive this fixed-baseline diagnostic: zero switch groups in either direction for raw/grid CO2, both clipping modes. Do not generalize across preprocessing or identify unique causal mechanism.

## Mathematics (standard algebra, not novelty)
Let H(w)=sum w_j M_j+lambda I, V(w)=sum w_j v_j, beta=H^{-1}V. Delta_T=2 beta^T v_T-beta^T M_T beta. Along zero-sum direction u, d beta=H^{-1}sum u_j(v_j-M_j beta); d Delta_T=2(v_T-M_T beta)^T d beta. For finite swap w to w', d=beta(w')-beta(w)=H(w')^{-1}sum (w'_j-w_j)(v_j-M_j beta(w)); exact target gain change=2(v_T-M_T beta)^T d-d^T M_T d. Derived by subtracting normal equations and expanding the quadratic. Applies to unclipped correction, fixed baseline and representation; target moments need labels. No source-only prediction guarantee. Finite swap formula derived analytically, not separately tested in this run.

Actual checks: direct sklearn ridge vs moment solve max coefficient discrepancy 4.999e-14; derivative vs centered difference max absolute discrepancy 3.450e-4, passed relative/absolute tolerance 1e-4; target moment gain vs measured gain max discrepancy 3.202e-10. All unit accounting and unique keys passed. Causal process prefix checks passed; numeric BIFF12 reader first three rows per heat verified against pyxlsb (not exhaustive equivalence). No independent statistical confirmation.

## Reproducibility
Full code, local locked protocol, full CSVs and manifest delivered separately in Fixed_Residual_Diagnostic.zip, not uploaded to GitHub in this commit; raw data excluded.
- protocol.md bc44d49011d8dd1ec15b464ec74e8e7404e72e15c9858b5e97ed0e87fe605bda
- run.py c67405387f224af2a29419cf5d2c6f850bce7d77aba817dfa2b7234aa6a881c2
- units.csv b7bfb4563943f85ec2e66d8d8e152b4a39c1dbc008b88eee9789d46ffe44f048
- pairs.csv dc54fa3a191f3a3b8f7ad700a616af5990b13f608d47e0f5cc8ff88bb34aa458
- groups.csv aee2a59cf7d4f28e5c6612e3d32e73f201715046fd28de506d4526d714c66e45
- checks.csv 820fbfd96ad18d7d98c1e4ceda0c30b9bdab37d944a12a7d87fe5f4e23de5b2a
- summary.csv d11e6d6416c635164e8455463e22971b2725e77d85118aca437585f883b48235
- manifest.json 4fd4a843f942148bb2b032243c08597c8c00a72a6009655b7c75b695bd46c0f7

## Gate
Keep E for cross-industrial generality, Q2 not ready. NASA Milling Wear metadata (https://data.nasa.gov/dataset/milling-wear) and published descriptions indicate 16 experimental cases, independent microscope flank-wear reference, current, vibration, AE, material/feed/depth boundaries; plausible controlled machining-domain replication, not yet verified independence, missing labels, license or raw files; no gain signs examined. Pesaran & Timmermann 2007 (https://www.sciencedirect.com/science/article/pii/S0304407606000418) already address estimation-window tradeoffs under breaks; no novelty established. Next: qualify independent data and closest prior art; evaluate one predictive criterion with locked comparators and unseen domains before claiming new theorem. No frozen work or manuscript modified.
