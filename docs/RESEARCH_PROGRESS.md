# Research progress

Last updated: 2026-12-06

## Stage 1 — Cross-device incremental-risk partial identification
- Defined the target estimand as the paired risk difference between two frozen predictors.
- Established non-identification from source data and unlabeled target features without restrictions on target conditional labels.
- Derived sharp squared-loss population bounds under physical support and a bounded conditional-mean shift.
- Added a stratified finite-sample confidence construction with simultaneous coverage under independent representative labels.
- Status: conditional theory complete; source/target estimation uncertainty, temporal dependence and empirical BOF validation remain open.
- Main note: [stratified risk certification](theory/2026-12-06_stratified_risk_certification.md).

## Stage 2 — Minimax supervision complexity
- Derived a sequential KL information lower bound for any adaptive stratum-sampling policy.
- Solved the fixed-budget subset allocation within the Hoeffding procedure family by a scalar threshold equation.
- In a centered bounded-observation submodel, constructed a least-favourable pair and proved matching minimax rates.
- Constructed a sequential likelihood-ratio test attaining the asymptotic leading constant in that submodel.
- Distinguished separated binary testing from honest three-way certification; recorded the stricter sufficient condition for the latter.
- Status: T5–T8 proved under explicit assumptions; not a general result for asymmetric boxes, temporal dependence, misspecified transfer constraints or unequal costs. Novelty and BOF applicability not established.
- Main note: [minimax supervision theory](theory/2026-12-06_minimax_label_budget.md).
- Formalization commit: [8073946](https://github.com/zhoushuming073-cell/bof-offgas-soft-sensing/commit/8073946d95e5db7f2ee15fdc4f5ba0104ff70b60).

## Stage 3 — In progress
Planned work:
1. Asymmetric structural intervals and direction-specific certification.
2. Anytime-valid three-action sequential decision: positive, negative, abstain.
3. Robustness to bounded transfer misspecification and a limited mass of violating target states.
4. Confidence bounds under beta-mixing temporal dependence.
5. Cost-aware allocation under unequal assay costs and calendar-time constraints.

No empirical claim is made until the sampling assumptions are checked against independent BOF heats and the available source/target labels.
