# Theory progress checkpoint — 2026-12-06

## Scope
Research question: certify the incremental target-device squared-loss value of a frozen fusion predictor over a frozen baseline under sparse supervision, uncertain transfer restrictions and industrial sampling constraints. This is a predictor comparison, not a causal claim about the sensor.

## Stage status

| Stage | Results | Status |
|---|---|---|
| 1 | T1 non-identification; T2 sharp population bounds; T3 stratified finite-sample confidence construction; T4 monotone narrowing | Conditional proofs; source/target nuisance estimation remains |
| 2 | T5 sequential KL lower bound; T6 threshold subset optimization; T7 matching minimax rate; T8 leading constant in a centered separated binary submodel | Conditional proofs; not general minimax |
| 3 | T9–T13 honest certification, asymmetric/noncentered box, sequential decision, costs and calibrated envelope; T14–T18 fixed-subset obstruction, three-action confidence sequence, cost proxy, transfer-misspecification robustness and beta-mixing design | Conditional proofs/design bounds; no empirical BOF validation |
| 4 | Literature, data-feasibility and falsification audit; repeated-block and invalid-structure stress tests; exploratory flame benchmark | Exploratory audit; not confirmatory external replication |

Canonical notes:
- [Stage 1](2026-12-06_stratified_risk_certification.md)
- [Stage 2](2026-12-06_minimax_label_budget.md)
- [Stage 3 base](2026-12-06_honest_risk_certification.md)
- [Stage 3 extensions](2026-12-06_stage3_robust_temporal_extensions.md)
- [Stage 4 falsification audit](2026-12-06_stage4_falsification_audit.md)
- [Research progress log](../RESEARCH_PROGRESS.md)

## Key mathematical distinctions

1. The Stage 2 threshold F(t)=gamma is for a separated binary sign test; the honest fixed-subset power threshold is F(t)=gamma/2 because the unresolved structural width must be smaller than the separation margin.
2. T5–T8 leading-constant optimality applies only to a centered, endpoint-realizable bounded-observation submodel with iid representative labels and equal costs.
3. T9–T13 are conditional on their stated endpoint-realizability, interior-probability, and sampling assumptions. T11's Hoeffding supermartingale is a baseline, not a novelty claim.
4. T14 proves an exact fixed-subset structural-width obstruction under endpoint-realizability and common sampled-stratum laws. T15 provides a conservative anytime-valid three-action confidence sequence. T16 is optimal only for its continuous Hoeffding-width proxy. T17 needs a defensible additive slack or violation-mass cap. T18 needs a known beta-mixing envelope or a defensible independent heat-level sampling unit.
5. The transfer bound is a modeling assumption. If it fails without a calibrated slack/contamination budget, only physical-support bounds remain valid.
6. Repeated sensor rows within a furnace heat are not independent labels. Use heat-level clusters or a justified dependence model.

## Falsification and data constraints

The Stage 4 audit reports:
- Ten historical BOF heats only; no independent new BOF heats. Spectral grids differ between B/C cohorts and device identity/units remain unverified.
- Industrial-hall data have many rows but candidate independent units are not established.
- The Zenodo flame spectra have repeated conditions and are not BOF converter data.
- Repeated-block simulations invalidate iid sequential boundaries; an invalid structural box can produce near-certain wrong certification.
- A source-only flame SET1/SET2 benchmark shows sign reversals across datasets and is exploratory, not external BOF validation.

These findings block a BOF-specific empirical claim until new aligned, unit-verified and independently sampled heats are available.

## Literature and novelty status

PEAK (Cho, Gan & Kallus, ICML 2024) is a close multi-stream anytime-valid composite-testing baseline. Controlled sensing with non-uniform costs, partial identification, optimal recovery, robust domain adaptation and beta-mixing block coupling are established literatures. The threshold equations and simple union-bound confidence sequences are not sufficient by themselves to establish originality.

**Decision: REVISE.** Continue mathematical development, but do not claim a new paradigm, global minimax optimality, causal sensor value, external BOF validity, or SCI readiness. Next gates are theorem-level comparison with PEAK/controlled sensing, independent heat-level data, calibrated transfer slack, and stress tests under dependence and misspecification.
