# 工业辅助传感信息增量价值研究 | Research Repository

> [!IMPORTANT]
> **唯一活跃科研课题（作者确认，2026-12-08）**
>
> **分布偏移下工业辅助传感信息增量预测价值的跨域反转机制与数学判据研究**
>
> *Cross-Domain Reversal of Incremental Predictive Value of Auxiliary Sensor Information under Distribution Shift: Mechanisms and Mathematical Criteria.*
>
> 后续 AI / Codex 首先阅读 [AGENTS.md](AGENTS.md) 和 [RESEARCH_SCOPE.md](RESEARCH_SCOPE.md)。本纲领覆盖历史科研计划与旧论文大修指令；其他课题冻结，不再并行扩张。

## 当前主线与下一步

**科学问题：** 同一源域冻结模型对中，新增辅助传感信息的源域正增益何时不能迁移至目标域？固定训练规模时，源域训练样本组成是否改变增量价值的符号及失效边界？

**当前证据：** BOF 有探索性反转候选，但训练规模和组成尚未分离；独立跨工业复验、预测性数学机制和原创性均未建立。此前科研裁决 E 仍有效，不是已证明的共性结论。

| 优先级 | 下一阶段研究任务 |
|---|---|
| P0 | 固定训练规模、源验证炉与目标面板，穷举训练炉组成，双向双气体、强基准及标准预处理，保留全部结果 |
| P0 | 精读预测失效、因子稳定性与训练窗口文献；寻找并资格审查独立工业数据 |
| P1 | 解释残差修正对齐与修正能量、源组成敏感性；排除替代解释 |
| P1 | 仅在证据与文献差异成立后，建立一个针对性的原创数学模型/失效判据 |
| P2 | 独立工业复验、证伪与 go/no-go；决定是否重写论文 |

**活跃科研分支：** [research/auxiliary-gain-refocus](https://github.com/zhoushuming073-cell/bof-offgas-soft-sensing/tree/research/auxiliary-gain-refocus)（当前分支）。

关键证据与文献：[科学裁决](https://github.com/zhoushuming073-cell/bof-offgas-soft-sensing/blob/65980fb3feaccace7e0a782216f7ac28fb5af3d0/SCIENTIFIC_GO_NO_GO.md) · [现有实验协议](https://github.com/zhoushuming073-cell/bof-offgas-soft-sensing/blob/65980fb3feaccace7e0a782216f7ac28fb5af3d0/PRIMARY_EXPERIMENT_PROTOCOL.md) · [结果与复现](https://github.com/zhoushuming073-cell/bof-offgas-soft-sensing/blob/65980fb3feaccace7e0a782216f7ac28fb5af3d0/results/refocus/README.md) · [金融计量文献与方法路线](https://github.com/zhoushuming073-cell/bof-offgas-soft-sensing/blob/65980fb3feaccace7e0a782216f7ac28fb5af3d0/docs/literature/2026-12-08_finance_forecast_instability_bridge.md)

**已冻结：** 物理时延不可识别、稀疏监督与序贯/极小极大认证（包括有限池随机前沿）、Stage 19–26 代理测量理论、原论文 V1.0 大修。仅在直接支撑主课题时复用既有成果。金融因子研究仅用于方法借鉴。旧竞赛仓库不修改。

---

## 历史研究资产（冻结，不是当前工作计划）

<details>
<summary>展开原 README 快照与历史复现入口</summary>

> **paper-production / 论文成果产出分支** — 本分支为论文成果产出流水线，不是科研主战场。论文源稿、图表、公式、模型表达、编译及交付成果统一放在 [paper/](paper/README.md)。研究实验、证伪、数学推导与原始证据继续在科研分支维护；本文下方保留继承的研究快照，仅供追溯。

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

</details>
