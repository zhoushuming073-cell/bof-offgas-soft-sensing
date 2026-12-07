# AGENTS.md — 科研执行总纲（2026-12-08）

本文件是仓库级科研指引，由作者确认。与旧 README、进度日志、论文大修指令或历史 Stage 的后续计划发生冲突时，**以本文件与根目录 RESEARCH_SCOPE.md 的最新作者决定为准**；不得把历史计划当作当前任务。更晚的作者明确指令优先。

## 1. 唯一活跃课题（不得擅自扩张）

**分布偏移下工业辅助传感信息增量预测价值的跨域反转机制与数学判据研究**

Cross-Domain Reversal of Incremental Predictive Value of Auxiliary Sensor Information under Distribution Shift: Mechanisms and Mathematical Criteria.

研究的是源域训练且冻结的基础预测器 b(X) 与增强预测器 f(X,Z) 的配对风险差 D=(Y-b)^2-(Y-f)^2，域内均值 Delta_d。重点问：源域独立验证增益为正时，何种条件下目标域增益衰减或反转？固定训练规模及评价面板后，训练样本组成如何影响反转？能否建立可证伪、可迁移、具有预测价值的数学判据？

不以首次发现负迁移为创新，也不假定工业界普遍相信更多信息必然更好。目标是具有跨工业解释潜力的科学增量，不是专门优化 BOF 精度，不是以增加数学定理数量为进度。

## 2. 开工前必读与分支

- [RESEARCH_SCOPE.md](RESEARCH_SCOPE.md)：研究边界、停止条件。
- [最新科学裁决](https://github.com/zhoushuming073-cell/bof-offgas-soft-sensing/blob/65980fb3feaccace7e0a782216f7ac28fb5af3d0/SCIENTIFIC_GO_NO_GO.md)：E，跨工业共性与可靠反转尚未成立。
- [科学假说](https://github.com/zhoushuming073-cell/bof-offgas-soft-sensing/blob/65980fb3feaccace7e0a782216f7ac28fb5af3d0/SCIENTIFIC_HYPOTHESIS.md)、[已有实验协议](https://github.com/zhoushuming073-cell/bof-offgas-soft-sensing/blob/65980fb3feaccace7e0a782216f7ac28fb5af3d0/PRIMARY_EXPERIMENT_PROTOCOL.md)、[复现与结果](https://github.com/zhoushuming073-cell/bof-offgas-soft-sensing/blob/65980fb3feaccace7e0a782216f7ac28fb5af3d0/results/refocus/README.md)。
- [金融计量方法借鉴与16篇文献](https://github.com/zhoushuming073-cell/bof-offgas-soft-sensing/blob/65980fb3feaccace7e0a782216f7ac28fb5af3d0/docs/literature/2026-12-08_finance_forecast_instability_bridge.md)。

先检查 git status、分支、远程 HEAD、未提交文件和最新研究记录。活跃科研分支为 `research/auxiliary-gain-refocus`；如在 main，先安全切换或另建 worktree，保护现有工作，不得 reset/clean/force-push。main 保留历史研究和首页导航，仅在作者授权下同步文档。不得修改旧竞赛仓库 B-APMCM、原论文分支或封存分支；不得盲目合并 main 的旧理论线。若工作区存在冲突，报告并保护，不擅自覆盖。

## 3. 当前优先任务（依赖顺序）

P0 — 固定规模的训练组成控制实验（首要实质工作）。在已有 BOF 档案中，每次固定一个源验证炉和同一完整目标面板；6C 源域对其余5炉穷举3炉训练组合，6B 源域对其余3炉穷举2炉组合；另做双方共同可行训练规模的敏感性与固定组成规则下的规模分析。先冻结新协议，再拟合。双向、CO/CO2 双通道、30秒因果预测、相同评分域；匹配 Ridge/PLS、标准光谱预处理；固定超参数或严格源内选择。保存全部组合（含无源增益和反例），逐炉风险及源/目标增益。比较同规模组成差异，不把重叠模型和时间帧当独立样本。

P0 — 并行完成近邻文献定位及独立工业数据资格审查。以预测失效、估计窗口、条件预测能力、增量信息、工业校准迁移与分布偏移归因为近邻；核对原文、DOI、具体结论及重复风险。新数据必须有清晰真实源/目标边界、可信参照标签、充分独立批/设备/事件、可定义嵌套传感器集合及使用权限。在查看增益符号之前记录入选与排除理由。Zenodo 是同工况复测，Hall 独立参照及事件边界未验证，Mendeley 延迟注入与 Hall 同源；三者不得伪装成多个独立工业验证。

P1 — 机制检验。报告 e=Y-b，h=f-b，A=E[eh]，Q=E[h^2]，Delta=2A-Q。区分对齐恶化和能量过大；用固定基准/固定特征表示的加权岭回归做受控诊断，并与完整重拟合区别。排除训练规模、弱基准、异常炉、预处理与阶段组成等解释。现有恒等式和标准矩阵代数不算原创。

P1 — 在现象和文献差异得到支持后，探索**一个**直接服务该现象的原创数学模型或失效判据。明确假设、可识别性、反例、可证伪预测。目标残差相关量依赖目标标签，不能冒充无标签预警；无标签保证必须有可辩护的跨域限制。比较简单源验证、漂移距离及缩幅基准，在未见独立环境检验预警准确性、漏报、误报和适用边界。

P2 — 独立复验及新一轮 go/no-go。只有科学发现、差异化贡献及可靠证据成立，才重新组织独立论文。不能凭题目、证明数量或算法复杂度宣布 SCI 二区成熟。若现象被否定、证据不足或近邻文献已解决，则收缩或停止，不为保住论文而更改实验直到成功。

## 4. 冻结清单

物理传输时延不可识别（只保留因果发布时点约束）、稀疏监督/序贯认证（含 C1–C5、F1–F4 及其后续确定性/随机有限池前沿）、Stage 19–26 的不完美代理与信息成本博弈：全部保留历史成果，禁止主动扩张；只有直接服务唯一主课题时才复用已有工具。金融因子只作为方法论来源，不另设金融实证课题。暂停旧 Manuscript V1.0 大修。

## 5. 科研纪律与每次交付

真实数据与实际执行结果优先；缺文件明确列出，不伪造数据或占位。源验证与目标测试隔离，禁止目标标签调参及后验挑选；区分探索与确认，统计推断按独立单位、明确多重性及相关性；完整记录数据哈希、协议、代码、种子、依赖、输出和负结果。不得以十炉档案推出工业总体规律或硬件因果关系。当前证据仅为探索性，训练规模与组成仍待分离，新的独立工业数据与原创性仍是阻断项。

每轮提交/汇报应写明：对应唯一课题的哪个科学问题、实际完成内容、可复现证据、反例和未解决限制、下一项最高优先任务。不得用纯文档更新宣称实验已运行。保持版本历史，提交前校验 diff 与目标分支。
