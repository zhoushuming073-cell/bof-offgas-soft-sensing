# Stage 4 — Falsification and research audit
Date: 2026-12-06. Exploratory, not confirmatory. T1–T13 remain conditional; novelty and BOF external validity are not established.

## Literature
Donoho (1994), Statistical Estimation and Optimal Recovery; Goldenshluger, Juditsky and Nemirovski (2015), https://arxiv.org/abs/1311.6765 ; Juditsky and Nemirovski, https://arxiv.org/abs/1412.1605 ; Cho, Gan and Kallus (2024), PEAK, https://proceedings.mlr.press/v235/cho24a.html ; Zrnic and Candes (2024), https://proceedings.mlr.press/v235/zrnic24a.html ; active anytime-valid RCPS, https://arxiv.org/abs/2406.10490 . These cover modulus-based minimax theory, convex composite testing, multi-stream sequential testing and active statistical inference. F_c(t)=sum w_j min(z_j,t sqrt(c_j)) equals max sum w_j v_j subject to 0<=v_j<=z_j and v_j<=t sqrt(c_j), a box half-difference modulus in a weighted infinity metric. Thus standalone novelty of the threshold is weakened. This reduction does not prove that Donoho's results imply the entire bounded sequential theorem. Full PEAK text could not be accessed in the browser; complete theorem-level equivalence audit remains open.

## Data audit
Actually inspected all three uploaded data sources. BOF Data.zip SHA256 cb662ce5ea17c247d0733ec8a4245fec37abf82d823a0ddc08597b300d95a727 matches existing manifest. Ten XLSB heats, 4 B-prefix and 6 C-prefix, each 2051 columns including sequence, 2047 spectral channels, oxygen and two gas variables. Historical audited frame count 13589. Spectral grids differ between cohorts; device identity and physical units not verified. No independent new BOF heats.
Industrial hall: 248502 rows, 23 columns, 9 sensor nodes, 8 experiment numbers including 0 (207938 rows), 207937 Background rows, all Valid_Experiment=1, no missing CO/CO2. Candidate groups not verified independent units.
Zenodo DOI 10.5281/zenodo.14733117: SET1 and SET2 each 3030x1024 finite spectra, 303 distinct condition vectors with 10 repeats each; identical condition sets and wavelength grid (282.375–551.368). Third response range .77–1.25. No BOF oxygen baseline or verified converter metadata. No raw data committed.

## Actual stress experiment
Reproducible script: scripts/stage4_falsification.py (commit fba251c59da19f0ddf24bb0751f573456e264b22). Seed 20261206, 10000 trajectories each. Stage 3 A=.1, B=.0055, cap=4612, delta=.025. Valid null p=.555, omitted contribution=-.0055. Repeat independent Bernoulli observations within blocks to violate conditional independence while keeping the marginal mean. Results in order negative, abstain, positive, mean count:
- iid: 0,9867,133,4587.0228.
- repeat 10: 87,4624,5289,2844.6578.
- repeat 50: 2805,638,6557,803.9345.
- invalid structural box: 0,11,9989,1546.523. Here p=.595, H2 mean=-.1, H3 mean=0, true Delta=-.0105. Observed H1 law also compatible with a positive world under nominal box.
- corrected independent block unit: 0,9858,142,4585.3443.
Null false certificate rates 1.33%,53.76%,93.62%,1.42%; invalid box 99.89% wrong positive. Corrected cap counts independent blocks, not frames; comparison not equal-cost. Synthetic stress, not estimates of actual BOF correlation.

## Repair
With independent representative heats, G_i=sum D_it/T_i is bounded regardless of within-heat dependence, so apply Stage 3 to heat-level means. Equal-heat estimand E G differs from frame-weighted E(TG)/E(T); positive denominator allows sign testing of bounded heat totals if T has a known bound. No verified independence across actual heats; no beta-mixing rate estimated. Finite historical population inference is not future heat inference.
For e(w)=distance(mu_T(w),[A(w),B(w)], projection yields |Delta-Delta_projected|<=2 E|h|e. A justified bound kappa on this term enlarges [L0,U0] to [L0-kappa,U0+kappa]. Without a calibrated bound no unconditional validity. Arbitrary omitted-stratum misspecification is not detectable by sampling H1 alone.

## External exploratory benchmark
Fixed source-only group split (212 train,91 holdout; sklearn random_state=2026). Same holdout condition IDs in SET1 and SET2. Predict third stored response normalized by training range .77–1.25 using StandardScaler and Ridge(alpha=100); first 512 wavelengths versus all 1024, predictions clipped to [0,1]. No target fitting. Both predictors optical, not process versus optical BOF comparison.
SET1 heldout MSE .021605896629 vs .019048808784; gain +.002557087845.
SET2 heldout MSE .021609987867 vs .025270508882; gain -.003660521015.
29/91 condition gains reverse sign; target 37 positive,53 negative,1 zero. Median absolute shift .002599564368, max .047076142700. Descriptive only; no confidence interval or independent device causality; inspected target subset cannot later be treated as untouched confirmation. Model and split chosen exploratorily. No claim of universal negative transfer.

## Decision
REVISE. Focus on heat-level honest certification and physically justified transfer constraints; benchmark PEAK, label-only and active inference. Obtain new aligned optical/process/analyzer BOF heats with verified units, timestamps and campaign IDs; 30–50 additional heats is a collection target, not a power calculation. If unavailable, rescope or halt BOF-specific claims. No claim of established new paradigm or SCI readiness. Only SCI repository edited.
