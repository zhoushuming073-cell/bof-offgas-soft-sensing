# Theory progress checkpoint — 2026-12-06

## Scope and status
Research question: certify the incremental target-device squared-loss value of a frozen fusion predictor over a frozen baseline under sparse representative supervision. This is a predictor comparison, not a causal claim about the sensor.

| Stage | Result | Status |
|---|---|---|
| 1 | T1 nonidentification; T2 sharp population bounds; T3 anytime stratified confidence set; T4 monotone narrowing | Conditional mathematical proofs |
| 2 | T5 stopped-experiment KL bound; T6 threshold subset optimization; T7 matching minimax rate; T8 leading constant for separated symmetric sign tests | Conditional mathematical proofs |
| 2 | 1,000 random-box algebra checks versus exhaustive subset enumeration | Passed, not empirical validation |
| 3 | Honest sign certification, asymmetric boxes, uncertain transfer assumptions and costs | Open at this checkpoint |

Canonical notes: [stage 1](2026-12-06_stratified_risk_certification.md), [stage 2](2026-12-06_minimax_label_budget.md). Stage 2 corrected commit: 0bfb9089e55b783bbe0fac12abe4307c4d36e892.

## Stage 2 summary
For known masses pi_j, individual ranges r_j, structural mean half-widths s_j, define w_j=pi_j r_j, z_j=s_j/r_j and F(t)=sum w_j min(z_j,t). For a separated binary sign test with margin gamma, t*=F^{-1}(gamma); sample only z_j>t* in proportions w_j. In the centered, endpoint-realizable bounded-observation model, expected minimax budget is asymptotic to log(1/alpha)/[2t* log((1/2+t*)/(1/2-t*))] as alpha goes to zero. Assumes independent on-demand draws, fixed valid structural constraints, and equal label cost.

Critical distinction: binary separated hypotheses are not honest certification on the full parameter space. For a symmetric omitted-bias confidence interval, uniform certification power at margin gamma requires 2B<gamma, not merely B<gamma. Stage 3 must specify separate validity and power requirements and prove its own lower bounds.

## Decisions and blockers
- Stage 1–2 mathematics is a working foundation, not a validated novel paradigm. Literature equivalence audit is incomplete.
- No BOF deployment or empirical coverage claim; paired aligned labeled source/target data, furnace-level independence, calibration of transfer radii, and feasible label-acquisition design remain blockers.
- Next milestone: establish honest positive/negative/abstain certification with full-class false-certificate control and explicit high-power guarantees beyond gamma. Derive a matching lower bound, then consider asymmetric boxes, unequal costs, and uncertain transfer bounds. Separate proof, simulation and literature status.
- Record each completed stage in this SCI repository; do not edit the old B-APMCM competition repository.
