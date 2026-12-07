> **论文分支 / Paper production branch** — 本分支为论文成果产出流水线，不是科研主战场。论文源稿、图表、公式、模型表达、编译及交付成果统一放在 [paper/](paper/README.md)。研究实验、证伪、数学推导与原始证据继续在科研分支维护；本文下方保留继承的研究快照，仅供追溯。

---

# BOF Off-Gas Soft Sensing — Research Repository

This repository develops a research programme for statistically defensible soft sensing in basic oxygen furnace (BOF) off-gas monitoring. The current theory studies imperfect proxy measurements, bounded-purity calibration cohorts, partial identification, and the information cost of selective direct adjudication.

**Research status (6 December 2026):** theoretical prototypes and synthetic experiments are being developed. The current results are not yet validated on BOF production data and do not establish an SCI Q2-level novelty claim.

## Research map

- [Research progress log](docs/RESEARCH_PROGRESS.md) — chronological record of assumptions, theorem audits, corrections, experiments and decisions.
- [Feasibility-corrected identified set](docs/theory/2026-12-06_bounded_purity_feasibility_correction.md) — exact LP projection under probability constraints.
- [Anytime-valid confidence projection](docs/theory/2026-12-06_bounded_purity_anytime_confidence_projection.md) — beta-mixture confidence sequences and finite-sample false-safe control under iid streams and a common channel.
- [Global proxy-only characteristic cost](docs/theory/2026-12-06_bounded_purity_global_characteristic_cost.md) — perspective-polytope representation and inverse-KL/LP computation.
- [Stage 20 — optional anchor adjudication](docs/theory/2026-12-06_stage20_optional_adjudication_design.md) — pairwise calibration lower bounds and local five-action Fisher design.
- [Stage 21 — three-ticket characteristic cost](docs/theory/2026-12-06_stage21_three_ticket_characteristic_cost.md) — simple-corner formula and its feasibility qualification.
- [Stage 22 — five-action characteristic game](docs/theory/2026-12-06_stage22_five_action_global_game.md) — nonconvex max–min game and numerical saddle candidate; global optimality remains unproved.
- [Stage 23 — global rate, anchor necessity/sufficiency and prior-art audit](docs/theory/2026-12-06_stage23_global_gamma_necessity_sufficiency_and_prior_art.md) — q0=0.32 numerical enclosure, endpoint-purity constructions, joint-identification proof, and Degenne–Serré/SCALE mapping.
- [Stage 24 — one-point saddle certificate and validated bounds](docs/theory/2026-12-06_stage24_one_point_saddle_certificate_and_validated_bounds.md) — global proof reduction that avoids minimax interchange, plus a rigorous interval-computation plan and audit of current numerical limitations.
- [Stage 25 — bounded channel drift and robust proxy-only certification](docs/theory/2026-12-06_stage25_bounded_channel_drift_robust_certification.md) — sharp symmetric drift breakdown radius and an LP feasibility oracle for the three-cohort proxy-only model.
- [Stage 26 — critical heterogeneity with priced paired calibration](docs/theory/2026-12-06_stage26_critical_heterogeneity_asymptotics.md) — exact five-action observational-equivalence radius and local Fisher-information cost expansion for a common-channel safe truth against a drift-expanded unsafe alternative. The symmetric bound is coordinate-wise in false-positive rate and sensitivity; it is not two-sided uncertainty under both hypotheses.

## Reproducibility

The theory scripts require Python, NumPy and SciPy. Example commands:

~~~bash
python scripts/bounded_purity_identified_set_lp.py
python scripts/bounded_purity_anytime_confidence_projection.py
python scripts/bounded_purity_global_characteristic_cost.py
python scripts/stage20_optional_adjudication_design.py
python scripts/stage21_three_ticket_characteristic_cost.py
python scripts/stage22_five_action_game.py
python scripts/stage22_interval_lower_bound.py
python scripts/stage23_five_action_global_gamma.py
python scripts/stage23_interval_lower_bound.py
python scripts/stage25_bounded_channel_drift.py
python scripts/stage26_critical_heterogeneity.py --output results/stage26_critical_heterogeneity/summary.json
~~~

Synthetic outputs are stored under the corresponding results/ subdirectories. They are methodological checks, not industrial validation.

## Maintained assumptions and limitations

The current sequential results rely on explicit assumptions including fixed iid acquisition streams, a shared misclassification channel across calibration cohorts, bounded anchor purities, and a specified observation/action cost structure. These assumptions must be checked or replaced before drawing conclusions about BOF operation. In particular, within-heat dependence, channel drift, cohort-specific sensitivity/specificity, and the physical meaning and cost of direct adjudication remain open empirical design questions.

The former competition repository is a separate archive and is not modified as part of this research project.
