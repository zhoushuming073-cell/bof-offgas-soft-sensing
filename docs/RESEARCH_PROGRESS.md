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

## Stage 3 — Honest certification and unequal costs
- T9–T13: full-class false-certificate control, threshold F(t)=gamma/2, matching order lower bound, capped anytime-valid three-way decision, cost-sensitive allocation and calibrated structural-envelope guarantee.
- 15000 synthetic trajectories; assumptions and limitations recorded.
- [Stage 3 note](theory/2026-12-06_honest_risk_certification.md). Commit cc8c7b81ce233e5cc47065cff4500ed361941516.
- No leading-constant claim for honest certification, no empirical BOF validation.

## Stage 4 — Falsification and feasibility audit
- Identified exact weighted-box modulus interpretation of threshold; standalone theoretical novelty downgraded. Full equivalence audit incomplete.
- Inspected uploaded BOF, industrial hall, and flame data. Ten BOF heats are historical development observations, not independent external replication.
- 50000 simulated trajectories: repeated-block dependence and false structural bounds cause severe false certification. Heat-level repair requires independent representative heats.
- Exploratory source-only ridge benchmark on flame SET1/SET2: gain +.0025571 versus -.0036605; not BOF validation and no device-causal claim.
- [Audit](theory/2026-12-06_stage4_falsification_audit.md), [script](../scripts/stage4_falsification.py).
- Decision: REVISE. Focus on physically supported structural restrictions, prospective independent heats, established method comparisons and robust calibration. If external BOF data unavailable, narrow or stop BOF-specific claims.
