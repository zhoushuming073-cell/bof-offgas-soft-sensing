# 科研主线纠偏前置审计 | 2026-12-08（北京时间）

## 工作区保护

审计时 GitHub 的 paper-production 为 60a9078ff84c78b39258bcf1c059fdc4b65235c1。paper/v1-sci-q2-revision 为 d69865a96b546119a99e7ee80de9317403453ff0，领先 2、落后 0，无第三项更新。逐文件核对远端 26 项差异和原稿正文、附录两个 Git blob，28/28 与本地 HEAD 相符。未操作旧竞赛仓库。

|远程提交|内容|本地对应提交|
|---|---|---|
|101783d432f0e32b89d0f6bd506d44f66e6101c8|REVISION_PREFLIGHT.md，原始文件、时钟和模型审计|66aa97b|
|d69865a96b546119a99e7ee80de9317403453ff0|25 个程序、审计及结果文件|283c82a|

本地是通过 GitHub 接口取回的选择性源文件快照，218 个已跟踪文件，没有配置 git remote。初始本地分支 paper/v1-sci-q2-revision，HEAD 283c82adc9cb627195361fa397107ac28606e05a，本地 paper-production 为 3240fb0。两套提交对象不能互换。未暂存的修改只有 paper/manuscript/main.tex 和 paper/math/appendices_proofs.tex，合计 +355/-702，索引无修改，无未跟踪研究文件。未见正在运行的实验、编译或采样任务。原始文件及十炉缓存仍在，不提交原始数据。

从远程 d69865a 新建 research/auxiliary-gain-refocus 继承完整 Git 树。在本地对应新分支上将两份未提交文件逐字节复制到 archive/pre_refocus/，正文 SHA-256 为 422e69bcbe13f7867934deaef9135b2e01a15ae40f91c67bb06a9f8492119636，附录 c6cf76515904155c988d2fdd1027cc93035b8569330bf26b89dcaac178300a48。它们是未编译的中间稿，引用的配套新图表和部分文献尚未齐备。原位置未改动。未执行重置、清理、历史重写、合并或强推。

## 逐项复审

|来源|已有证据及用途边界|
|---|---|
|scripts/revision_bof.py，results/revision/{range,bof,bof_folds}.csv|两通道值域、72 行汇总、480 行逐模型逐炉结果。跨批次用全部 4 或 6 炉训练，混合 LOHO 用其余 9 炉，二者不是同一冻结模型对。相对氧耗均值的模型差混合了模型家族和新增信息。保留数据读取、公共网格及因果特征。|
|scripts/revision_prefix.py、revision_bof.py，legacy_prefix.csv、prefix.csv|200 和 420 行前缀检查，最大偏差 4.974e-14。支持对应实现的时间可用性，不能证明独立域验证。|
|scripts/revision_zenodo.py，conditions.csv、strata.csv、zenodo.csv|303 个条件、54 行分层设计、108 行模拟抽样汇总。比较同一信息的两种处理方式，复用相同工况网格。两种窄包络分别漏掉 15、2 个工况，不能据此声称对未来工况的覆盖。|
|scripts/revision_bounds.py、rate_oracle.cpp，bounds.csv|36 行固定轨迹结果。事后范围和速率来自全档案，不作新工艺先验。|
|scripts/stage4_falsification.py，ar.csv、stress.log|16 个 AR 场景及重复块模拟。只检验抽样单位风险。|
|experiments/revision/{dro,conic_check,filter,diagnostics,finalize}.py|五份脚本哈希与原记录相同。两种块扰动、锥约束复核、递推滤波、事后强制半径和汇总。预测变量、反馈权限或调参对象发生变化，不能替代同算法的信息消融。部分脚本依赖单独缓存和历史中间文件，不将其列作本轮重跑。|
|scripts/reproduce_revision.sh、test_revision.py、experiments/falsification/test_falsification_integrity.py|旧流程、数值与隔离检查。旧分支白名单不包含新分支，历史通过记录不自动等于新实验通过。|

## V0.1 原稿与稿件关系

按原始提交读取。第 1 节提出光谱价值与风险认证，第 2 节覆盖炉气、延迟与序贯推断，第 3 节讨论时钟、非识别、发布信息和配对风险，第 4 节从固定轨迹扩展到总体认证与整群修复，第 5 节并列工业、外部与模拟方案，第 6 节报告滞后、跨组、稀疏账本及模拟，第 7 节讨论部署与边界，第 8 节总结。附录 A–C 证明延迟、轨迹与总体结论，D 另涉潜在比例与不完美代理。未提交中间稿已经转向认证并移除 D，但未验证同一冻结对在两域的增量。保留为独立支撑材料。

## 进入新研究前的限制

三份原始文件复核哈希与 REVISION_PREFLIGHT.md 一致。BOF 4/6 炉，设备与工况混杂，无独立新厂。SET1/2 具有相同工况。Industrial Hall 与 Mendeley 延迟实验共用一份 CSV，248502 行、9 节点、4 个日期，尚无独立参考仪器及可交换事件的保证。已看过历史目标分数，本次只能是锁定流程后的回顾性复核。没有证据可把混合 LOHO 与整批迁移的差直接解释为源域正增益的反转。下一步先核对文献、确定可检验量，再锁定分组及模型。
