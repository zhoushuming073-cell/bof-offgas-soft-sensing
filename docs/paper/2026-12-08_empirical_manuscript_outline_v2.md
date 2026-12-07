# Empirical manuscript outline V2.0 | 完整论文提纲
Date: 2026-12-08. Evidence snapshot: 4cb65419f3e5f9d215e64adad848c068d9b49337.
Sole active topic unchanged; controlled retrospective empirical case study and deployment failure analysis. Author requested an outline, not a new theory, experiment, submission, or modification of governing scope. E / G1 B0 / NO-GO Q2 remains.

## Title and abstract
转炉炉气软测量中光谱辅助预测的跨域增益反转：训练组成敏感性与部署判据的实证检验
Cross-Domain Reversal of Spectral Augmentation Gains in BOF Off-Gas Soft Sensing: Training-Composition Sensitivity and Empirical Evaluation of Deployment Criteria

Abstract: problem (source validation vs frozen target deployment); design (10 heats, 12,449 scoring frames, both directions and gases, fixed-size composition and equal-frame controls); results (3,199 source-positive of 6,880 comparisons, 2,489 reversed, 710 retained; 311 switching groups; initial formal source-superiority gate 0/4; stage intervention 4/52 and 4/85; no clear screen advantage at matched coverage); conclusion (observed archive-specific sensitivity; neither physical mechanism nor reliable prospective criterion established). Use exact denominators, not population probabilities. Keywords: BOF; soft sensing; optical spectra; distribution shift; incremental predictive value; training composition; deployment failure.
Evidence: E1–E5 in [repositioning](2026-12-08_empirical_manuscript_repositioning.md).
Gap: abstract final wording after independent reproduction, data rights and closest application literature; no generality, novelty or journal-rank claim.

## 1 Introduction
### 1.1 Industrial context and deployment decision
Explain 30-second-ahead prediction of observed CO/CO2 readouts and optional optical channels. Ask whether positive held-out source gain is enough to enable the augmented frozen model in another observed cohort. Do not assert an industry-wide belief or independent replacement of physical analyzers.
Evidence: [original protocol](../../PRIMARY_EXPERIMENT_PROTOCOL.md), [go/no-go](../../SCIENTIFIC_GO_NO_GO.md).
Gap: documented deployment practice and measurement calibration/engineering context; no new physical causal claim.

### 1.2 Scientific problem and research questions
RQ1: Does the sign of the paired risk difference differ across held-out source and target cohorts, including retained/nonpositive examples?
RQ2: With common validation/target panels and matched training heat count and equal-frame sensitivity, can changing training composition change the observed sign?
RQ3: How do alignment and energy account for evaluated harms, and does fixed-baseline isolation preserve the phenomenon?
RQ4: Does locked stage matching attenuate material switches; do three specified screens reduce harmful acceptances relative to simple comparators?
Evidence: full matched-composition, fixed residual, stage and screening records below.
Gap: all questions are retrospective on one finite archive; observed positive source gain is not population superiority.

### 1.3 Bounded contributions and paper map
Three proposed empirical contributions: (i) matched frozen-pair stress test and exhaustive composition controls; (ii) transparent label-dependent diagnostic and nonreplication audit; (iii) prelocked negative intervention and screening comparisons. No new mathematical theorem, first negative transfer discovery or successful method.
Evidence: [claim ledger](2026-12-08_empirical_manuscript_repositioning.md), [novelty audit](../literature/2026-12-08_claim_level_novelty_audit.md).
Gap: case-specific application novelty and publishability remain unconfirmed.

## 2 Related work
### 2.1 BOF flame spectroscopy and soft sensors
Contrast optical gas prediction, cumulative decarburization, source-fitted PCA/lag adjustment and within-converter holdout with our same-frozen-pair, nested-channel, cross-cohort risk design. An et al. (2026), DOI 10.3390/app16063059; Gao et al., DOI 10.1177/03019233241273473 (abstract only).
Evidence: [application and provenance audit](../research/2026-12-08_local_composition_and_application_gap_audit.md); An publisher HTML section-level checked; Gao restricted.
Gap: Gao full text; other closest primary BOF studies; collection identity and rights. No priority assertion.

### 2.2 Negative transfer, forecast instability and source composition
Rojas-Carulla et al. 2018; Pesaran & Timmermann 2007; Giacomini & Rossi 2010; Compton et al. Distinguish known mechanisms from case-specific matched design. Existing models already permit same-size sign reversal.
Evidence: [claim-level audit](../literature/2026-12-08_claim_level_novelty_audit.md).
Gap: systematic review and final publication-version verification; retain lower evidence labels for abstract/working-text access.

### 2.3 Shift diagnosis, unlabeled ranking and calibration transfer
Cai et al. DISDE, Garg et al., Morrison et al., Sun et al.; condition on explicit transport assumptions. The squared-loss accounting and lack of unrestricted target identification are classical diagnostics.
Evidence: same audit, [deployment screen](../../experiments/deployment_screen/README.md).
Gap: no independent calibrated comparison to advanced transported-risk approaches; do not imply superiority or that our simple screens exhaust existing methods.

### 2.4 Precise application gap
Potential distinction: same frozen nested-channel model pair, fixed causal information set, common target panel and matched training sizes, complete negative as well as positive deployment tests in BOF. Application gap is provisional.
Evidence: An comparison and 0/6 established mathematical novelty audit.
Gap: full-text application review and verified independent data; no confirmed first study.

## 3 Data and study design
### 3.1 Archive, domain definition and measurement provenance
10 heats: 4 6B, 6 6C; 12,449 scored frames; 0.5 s clock except one 1 s heat; 2,047 optical channels; CO/CO2 raw readings as prediction targets. 6B/6C are observed cohort labels, not identified physical instruments, separate plants or randomized regimes. Table of heat IDs, duration/frames, sampling, gas distributions, wavelengths and saturation.
Evidence: original protocol, [refocus results](../../results/refocus/README.md), provenance audit (6/6 6C wavelength fingerprint match to published table, no exact public-row match across 7,966 rows).
Gap: dates/serials, synchrony, gas reference traceability and publication license; no confirmed data overlap or independence from prior paper.

### 3.2 Causal prediction clock and features
Prediction at 30 s lead, scoring from 60 s; 16 process features from available oxygen/time information; spectral features from release-time rows. Common 345–1015 nm 256-grid; raw (retained saturation), grid (masked), SNV, MSC, SG derivative. Reference/standardization fitted only on training, fixed row transformations. Full-refit outputs clipped [0,100].
Evidence: original protocol and prefix audits.
Gap: true physical synchrony unverified; complete raw-reader equivalence and fresh reproduction pending. Distinguish training rows, scored frames and independent heats.

### 3.3 Frozen paired prediction and evaluation estimand
Baseline b(X), augmented f(X,Z) matched algorithm and training rows; primary Ridge mean loss penalty .3, PLS 8 components; historical XGB supplemental only. D=(Y-b)^2-(Y-f)^2; equal heat aggregation, Delta_S, Delta_T; G_d=Delta_d/R_b,d for positive baseline risk. Define observed source-positive, reversal (DS>0, DT<0), retained positive (DS>0, DT>0); report ties separately if present, not reclassify. Report MSE units separately by gas.
Evidence: original protocol and matched-composition README.
Gap: no population-level source superiority; no target tuning; do not pool unlike gas scales or treat R2 as paired gain.

### 3.4 Evaluation panels and composition controls
Original LOHO source and fixed half-source split with full other-cohort target. Later enumerate all subsets within a fixed held-out source heat and full target panel: BC k=2, CB k=3 primary; common k and other feasible sizes; two training sampling schemes (all eligible sampled rows and equal-frame). Define switching group with fixed direction, gas, algorithm, preprocessing, validation, k and sampling: both source-positive target-positive and source-positive target-negative compositions exist. Full-refit changes both b and f. Size increase vs same-size substitution analyzed separately.
Evidence: [full matched-composition](../../results/matched_composition/README.md) 344/344 tasks, 6880 comparisons, 35680 unit scores, 1280 groups.
Gap: dependent overlapping fits, unrandomized heats, unmeasured covariates; no independent episode; equal frame counts do not equalize stage mix.

### 3.5 Diagnostic decomposition and fixed baseline
e=Y-b, h=f-b, A=E[e h], Q=E[h²]; Delta=2A-Q. Half-amplitude diagnostic Delta(alpha)=2alpha A-alpha²Q with alpha=.5. Distinguish A<=0 from A>0 with excessive Q. Fixed b and representation trained on all nonvalidation source heats; equal-frame/equal-heat ridge residual correction without intercept trained on each subset, lambda=.3; linear and clipped versions separate. No claim of equal-resource superiority.
Evidence: [fixed residual diagnostic](../research/2026-12-08_fixed_residual_correction_diagnostic.md).
Gap: target A requires outcomes; baseline uses more source heats, residuals in-sample; cannot uniquely attribute full-refit switches to spectra. No expansion of algebra.

### 3.6 Stage-matching intervention and screening evaluation
Stage H: equalize each training heat's three release-time oxygen-consumption stages [0,1000),[1000,2000),[2000,infinity); preserve training sizes, fixed representations, target panel; sham weights and ESS. Material switch eligible if both GS>0 and GT endpoints at least +5% and at most -5%. Success C1<=.5 C0 and no material opposite signs; at least 2/3 eligible comparisons. 
Screens: L1=2AS-QT; L2=2(AS/sqrt(QS))*sqrt(QT)-QT with recorded zero convention; stage screen L3=sum_s(2theta_Ss-1)Q_Ts, theta_Ss=A_Ss/Q_Ss under support condition. Accept source-positive if score>0; compare harmful accepted and relative policy gain by direction/gas/mode vs matched-coverage energy and source-gain rank, with always-reject as baseline. Candidate assumptions not guarantees; target labels for evaluation only. 
Evidence: [locked stage protocol](../../protocols/2026-12-08_operating_stage_mechanism_falsification.md), [four-round review](../research/2026-12-08_mechanism_falsification_four_round_review.md), deployment screen README.
Gap: prior archive results known; sham and comparator ranks not independent or prospectively calibrated; no new threshold or criterion proposed.

### 3.7 Statistical uncertainty, chronology and reproducibility
Original formal H1a/b/c on fixed split Ridge-SNV only (4 direction/gas strata, 12 one-sided Bonferroni tests, Hoeffding bounded difference, conditional iid heat assumption). Condition on fitted models for descriptive heat-level percentile intervals; 5000 draws and seed 20261208 in original protocol. Later grid counts and paired interventions are finite-archive descriptions. Document all pre-computation locked protocols, posthoc diagnostics, no target tuning, hashes, versions, checkpoints, deviations and failures. 
Evidence: original protocol; [night closeout](../research/2026-12-08_night_research_closeout.md).
Gap: four source tests low power, independence not guaranteed, fresh full replay and full per-row artifact recovery pending, stage join fix not rerun from raw. No frame-level inference or naive binomial p-values on repeated comparisons.

## 4 Results
### 4.1 Original cross-cohort gain and failed formal gate (E1)
Present all four fixed-split and LOHO primary Ridge-SNV results, source gate 0/4 first; later gates unconfirmed. Then full exploratory scatter with all quadrants. CB Ridge-grid CO2 LOHO: DS 1.221, DT -18.366; source MSE 9.320 to 8.099, target 16.700 to 35.067. Counterexample fixed three-heat training DS 1.022, DT 1.097; BC XGB-SNV CO .643 to 23.679. Report single-heat removal and influential CO fold.
Evidence: original go/no-go; results/refocus.
Gap: conditional intervals and posthoc candidate are not multiplicity-adjusted confirmations; cannot infer zero effect or reliable population reversal.

### 4.2 Fixed-size and equal-frame composition sensitivity (E2)
All 6880 comparisons: 3199 source-positive, 2489 reversal, 710 retained, 311 switching groups /1280. Report full strata and all nonpositive/retained cases. Equal-row subfamily 3240 compositions, 440 groups, 1524 source positive, 1179 reversals, 159 global switching groups. Show held-out panels and representative single-swap examples; compare sizes separately (maximum k structurally has one subset). Target single-heat removal retains 100/159 switching groups; same endpoints in 98; two-source validation yields 4/300 strong 5% witness groups. X-only control 18/60 switches, no unique spectral attribution. 
Evidence: full matched-composition; night closeout. Earlier 3440 local comparisons are overlapping subset/earlier run, not added.
Gap: counts depend on grid design and overlapping data; robust witness sparse; no independent sample or causal intervention on physical training cohort.

### 4.3 Label-dependent failure diagnosis and fixed-baseline checks (E2/E3)
Of 2489 full-refit reversals, 1638 nonpositive target alignment and 851 positive alignment/excess energy. Half-amplitude rescues 471 of latter and none of former. Fixed-baseline 1440 pairs: linear BC/CB source positive 38/389, reversals 35/292, switching groups 0/40 and 22/60; clipped 40/406, reversals 35/286, switches 1/40 and 27/60. Raw/grid CO2 switch not reproduced in fixed-baseline design. Keep these distinct from full-refit counts. 
Evidence: matched-composition README, fixed residual diagnostic.
Gap: target labels used in A; in-sample residuals, unequal baseline resources; no predictive or unique physical mechanism.

### 4.4 Operating-stage intervention fails locked dominance hypothesis (E4)
3840 comparisons; 52 linear and 85 clipped material switches eligible; successes 4/52 (required 35) and 4/85 (required 57); median C1/C0 1.0293 and 1.1210; sham 0/5200 and 0/8500. Show all ratios, persistent switches, widening (30/52 and 62/85) and ESS. No redefinition of stages or endpoints. 
Evidence: four-round review and stage execution report.
Gap: four successes duplicate raw/grid cases; no independent-binomial inference; only this coarse stage hypothesis fails, no proof all operating effects absent. Final join-key repair not rerun end-to-end.

### 4.5 Deployment screens fail to establish useful advantage (E5)
Among 873 source-positive fixed-baseline records, 648 harmful. L1: 236 harmful/393 accepted vs energy 231, source rank 274; L2: 317/507 vs energy 320, source rank 357. Alignment restrictions violated 667/873 and 733/873. Stage screen lower bound violated 369/427 linear, 377/446 clipped; harmful 286/383 and 291/408 vs energy 283/383 and 283/408; source rank 291 and 289. Report stratified relative gain, coverage, harmful rejection and retained beneficial cases; stage policy relative gain negative across 8 direction/gas/mode strata. No clear improvement over energy rank; L2 slightly fewer harms is not established advantage. 
Evidence: deployment screen README and four-round review.
Gap: reused same 1440 pairs; matched coverage is retrospective not deployed cutoff; cannot claim real-world false-safe rate, risk guarantee or that all screens fail in general.

## 5 Discussion
### 5.1 What the controlled evidence supports
Archive-specific composition sensitivity under fixed observed panels and both directions, with heterogeneous non-replication. Full-refit and fixed-baseline identify different diagnostic questions. Source-only selection was insufficient in examined configurations.
Evidence: E1–E5.
Gap: no broad law or independently confirmed prevalence; distinguish observed negative gain from population harm.

### 5.2 Why the mechanism remains unresolved
Stage balancing did not generally attenuate material switches; negative alignment and excessive correction energy account for realized losses, not physical causes. Saturation, wavelength grid, operating history and instrumentation differ. Transported alignment needs additional target conditional-outcome assumptions; no independently determined physical budget.
Evidence: stage review, original go/no-go, [projected alignment](../research/2026-12-08_projected_alignment_physical_identification_gap.md).
Gap: calibration, synchronized reference, hidden variables and independent conditions; do not infer within-stage heterogeneity as unique cause. Keep classical identification discussion short.

### 5.3 Industrial deployment implications
Recommend separate target validation before enabling added channels, retain baseline fallback as a precaution, document composition and cohort metadata, evaluate paired gains by heat; candidate label-free screens not validated safety rules. Always-reject is reference zero incremental gain, not demonstrated optimal policy.
Evidence: screening comparisons and negative decision-value studies.
Gap: actual costs, thresholds, prospective acceptance protocol and independent utility not verified; no real-world deployment claim.

### 5.4 Limitations, external validity and application contribution
Only one archive of ten heats, source/target cohort definitions, repeated fits and small heat count, retrospective design, prior knowledge, physical provenance and license, incomplete replay and primary-literature access. Zenodo same-grid repeat, Hall lacks independent reference/event qualification, Mendeley same-origin; NASA and CiP-DMD candidates unqualified (B0). Not multiple industrial replications.
Evidence: night closeout and application/provenance audit.
Gap: G1 qualified independent data, complete primary literature and rights, third-party reproducibility. No Q2 inference.

## 6 Conclusion
State observed cross-cohort sign differences and controlled training composition sensitivity; state failures of locked stage intervention and tested deployment scores; acknowledge actual mechanism and prospective deployment criterion unestablished. No new theory or universal recommendation.
Evidence: E1–E5; original formal gate did not pass.
Gap: independent confirmation, permission and application novelty. No submission until gate review.

## Figures and tables (proposed, not generated here)
Fig 1 frozen paired train/validation/target design with causal timeline; Fig 2 all paired DS vs DT by direction/gas, distinguish split and algorithm; Fig 3 matched-size composition gains and equal-frame sensitivity with all eligible subsets plus counterexamples; Fig 4 A/Q diagnostic and half-amplitude outcomes (target-label-based); Fig 5 stage intervention paired C0/C1 or ratio with sham and fixed threshold; Fig 6 coverage/harm and relative gain for three screens and simple comparators, stratified. T1 heat metadata/provenance; T2 original primary gate and descriptive examples; T3 full grid denominators and robustness by stratum; T4 fixed-baseline diagnostic and nonreplication; T5 stage intervention outcomes; T6 screening comparisons. 
Evidence: corresponding sections above and actual archived outputs.
Gap: generate from verified row-level artifacts, not reconstructed summary values; label dependence and retrospective status in every caption; table/figure numbering provisional.

## Supplement and declarations
S1 full protocol chronology, split IDs, causal-prefix and data hash tests; S2 per-heat risk scores and full grids with negative/zero results; S3 fixed-baseline and classical algebra including D=2A-Q, finite swap only if necessary, and identification caveat (no theorem novelty); S4 stage weighting/ESS/sham and join deviation; S5 screens, comparator ranking, all strata; S6 provenance and rights, external eligibility register; S7 scripts, dependency versions, manifests, known replay limitations.
Declarations: data and code availability (actual rights/status only); funding, conflict, author contribution and acknowledgements verified by author; no invented declarations. Raw industrial data must not be publicly released without permission.
Evidence: existing protocols, reports, remote partial code, local archives.
Gap: recover full artifacts, permission, complete independent fresh replay; avoid claim all data/code public.

## Claim-to-evidence ledger and submission gate
E1–E5 retained only at finite-archive level, E6 classical identification background. Withdraw mathematical priority, identified hardware causality, industrial-general law, independent confirmed reversal, validated safety criterion and independent-frame inference. No synthetic counts added to industrial sample. No further theory or ad hoc refits. Before submission: verify legal data reporting and provenance; retrieve full artifacts and replay from clean environment with corrected join, reader check; complete closest primary application full texts; assess bounded application novelty and independent evidence. If independent data unavailable, retain strict exploratory case positioning; if rights or meaningful contribution inadequate, retain internal report. E/B0/NO-GO Q2 unchanged.

This outline is an editorial synthesis, not new scientific evidence. Source documents directly inspected at pinned head; no new data, model, theorem, literature search, figure generation or manuscript replacement. Proposed section ordering, figure numbering and emphasis are editorial decisions; preserve original results, protocols, frozen branches and old competition repository.
