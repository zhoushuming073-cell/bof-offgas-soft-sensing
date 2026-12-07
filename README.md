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

**当前证据（2026-12-08 更新）：** BOF 固定炉数及每炉行数的控制实验已完成。严格等行数子网格 440 组、3240 项比较中，159 组存在整体切换，3 组存在严格局部—整体分离；仅为复用十炉档案的描述性结果。机制消融未识别统一必要机制；同预算局部与随机搜索无明显实际优势；一般图论/离散凸分析工具非原创。独立工业复现与预测性判据仍未建立，科研裁决 E / NO-GO 投稿保持不变。

| 优先级 | 当前任务与状态 |
|---|---|
| 已完成 | BOF 固定规模和等行数穷举、分离机制诊断、同预算比较、28项近邻文献审查 |
| P0 | 获取并资格审查 CMP、NASA、MU-TCM，以及新登记的真实药品生产档案；按预注册锁定独立数据 |
| P1 | 仅对合格外部数据执行 H0-B/H1/H1L 及匹配机制诊断，保留全部负结果 |
| P2 | 若外部证据支持，检验一个可迁移、非循环且具有实际决策价值的判据；否则收缩或停止相应主张 |

最新入口：[四轮综合报告](docs/experiments/2026-12-08_four_round_scientific_synthesis.md) · [独立工业复验预注册](docs/experiments/2026-12-08_independent_industrial_replication_preregistration.md) · [原档案同步与复核](results/refocus/chat_archive_audit_2026-12-08.md) · [最新外部数据资格审查](docs/experiments/2026-12-08_external_dataset_eligibility_update.md) · [药品档案准入审计程序](experiments/independent_replication/audit_pharma_metadata.py)。药品原始文件尚未取得，合成测试仅验证审计程序，未完成新工业拟合。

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
