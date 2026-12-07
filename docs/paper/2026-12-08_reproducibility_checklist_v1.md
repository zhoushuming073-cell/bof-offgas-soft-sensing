# 论文复现清单 V1.0 — 2026-12-08

范围：当前唯一课题的受控回顾性 BOF 实证论文；审计基准 51b4f4aeda1b12b9d5d99bbbacf186b0592fa9bb（摘要和结果初稿）。不恢复冻结理论，不新增实验或改变原协议。状态 E / G1 B0 / NO-GO Q2。此次读取远端文件与报告、重新计算三份原始数据哈希、检查当前本地目录；没有执行全流程或生成正式图表。

## 1. 原始输入与权利
当前容器三份原始文件实际存在，重新算得 SHA-256 均与 results/refocus/manifest.json 相同：
- Data.zip: cb662ce5ea17c247d0733ec8a4245fec37abf82d823a0ddc08597b300d95a727（正文主数据，10炉、12449评分时点）
- Indoor Fire Dataset with Distributed Multi-Sensor Nodes_Industrial Hall.csv: b431b611a44e4282510bd53158aaa71512554481433d8f3a90f9475c17134839
- Zenodo 火焰光谱数据集.zip: 925aa32cdb9ba8af7bef180b1ee0997f9f29e97b9c23a504c19463918c5828ca
Hall、Zenodo仅为历史完整 refocus 入口依赖和辅助审计，不是本文独立生产复验。新增BOF和外部G1均未取得，不阻断旧结果的计算复现，但阻断独立实证确认。数据来源、权限、时钟/校准和独立生产批仍未完全核实。作者须取得合法研究、匿名结果发表、第三方受控复现许可；公开原始数据、外部计算平台另需明确允许。不得提交原始文件或从旧竞赛仓库擅自重发布。

## 2. 现存入口与输出（路径以各实验工作目录为准）
|论文节|已核实入口/证据|必需输入及输出|缺口|
|---|---|---|---|
|4.1 原始比较|scripts/reproduce_refocus.sh; scripts/requirements-refocus.txt; scripts/refocus.py; scripts/refocus_summary.py; scripts/refocus_patterns.py; experiments/claim2_matched/{prepare,run}.py；参见 results/refocus/README.md|三份原始输入，重建 data/cache；results/refocus/units.csv.gz（14392行，含辅助数据和阶段）、summary.csv、gates.csv、stage_mix.csv、influence.csv、signs.csv、prefix.csv、metrology.csv、manifest.json|需干净环境独立复跑；历史测试9项通过，入口仅调用test_refocus，另执行test_revision；历史首次pandas align列名冲突只修测试|
|4.2 完整组成|experiments/matched_composition/{run.py,replay_full.py,continue_sensitivity.py,analyze_sensitivity.py}|Data.zip；replay_full从零可重建；primary_units.csv仅恢复历史检查点时需要；sensitivity_units.csv.gz、sensitivity_pairs.csv、sensitivity_groups.csv、size_summary.csv、mechanism_summary.csv、switch_overlap.csv、nested_edges.csv、nested_summary.csv、loho_check.csv、sensitivity_manifest.json；远端 results/matched_composition/ 有manifest及四种汇总|完整行级文件未上传；replay_full仅语法/检查点测试，未从原始数据完整跑通；清理未知cache，逐批运行至344任务后再分析|
|4.2 稳健性|experiments/bof_robustness/{archive_reader.py,run.py,analyze.py,joint.py}|Data.zip；full_units.csv.gz 9120条，controlled_units.csv.gz 90000条；full_groups.csv、full_pairs.csv.gz、controlled_groups.csv、controlled_pairs.csv.gz、joint_source_target.csv、manifest.json|历史已从原始数据复跑但非第三方独立复跑；完整输出/日志在历史包；读取器只核对每炉前三行|
|4.3 固定基准|docs/research/2026-12-08_fixed_residual_correction_diagnostic.md；历史包内 run.py, protocol.md 等|Data.zip；units.csv、pairs.csv、groups.csv、checks.csv、summary.csv、manifest.json；1440配对、7680逐炉评分|本次未取得历史包、无法核实完整命令/依赖，远端报告有单文件hash；恢复后按实际代码入口运行|
|4.4 工况匹配|docs/research/2026-12-08_operating_stage_mechanism_falsification_results.md；锁定协议见63f462f；历史包内 run_original.py、修正run.py、rebuild.py、audit.py|Data.zip、reference_pairs.csv；units.csv、pairs.csv、contrasts.csv、sham.csv、summary.csv，失败及修复日志|修正join键的版本未从原始数据完整跑通；本次无法核实CLI参数顺序，恢复代码后检查，不猜命令|
|4.5 L1/L2|experiments/deployment_screen/prospective/{audit.py,sensitivity.py}，README及protocol|将固定基准pairs.csv放入experiments/deployment_screen/（哈希dc54fa3a191f3a3b8f7ad700a616af5990b13f608d47e0f5cc8ff88bb34aa458）；依次运行两个脚本；prospective/observable_scores.csv、evaluated_scores.csv、policy.csv、bounds.csv、matched_coverage.csv、synthetic_swaps.csv、manifest.json|远端已有脚本和bounds.csv；pairs.csv和完整结果包需恢复；matched_coverage.csv在审计版本的prospective路径404|
|4.5 L3|docs/research/2026-12-08_projected_alignment_physical_identification_gap.md；历史包内 run.py、rebuild.py|python run.py /path/to/Data.zip reference_pairs.csv；pairs.csv、stages.csv、summary.csv、matched_coverage.csv、manifest及日志|完整历史包待恢复；1440对与4320阶段记录，不能与L1/L2算独立样本|

已核实运行指令：
- 根目录，在Python3.12.16环境：python -m pip install -r scripts/requirements-refocus.txt；bash scripts/reproduce_refocus.sh "$BOF_ZIP" "$HALL_CSV" "$ZENODO_ZIP"；python -m pytest -q scripts/test_refocus.py scripts/test_revision.py。脚本会写同名输出，应独立工作树。
- experiments/matched_composition 的独立干净副本，在3.13.5环境：python replay_full.py /path/to/Data.zip（可选批次任务数，完成344任务才执行 python analyze_sensitivity.py）。不要使用来历不明缓存或混入早期3440比较。
- experiments/bof_robustness 的独立副本：python run.py /path/to/Data.zip；python analyze.py；python joint.py。
- 仓库根目录：python experiments/deployment_screen/prospective/audit.py；python experiments/deployment_screen/prospective/sensitivity.py（先放入哈希匹配输入）。
- L3在历史包解压目录：python run.py /path/to/Data.zip reference_pairs.csv。
以上为已查到的运行入口，未宣称本轮执行。

## 3. 历史实验包恢复（当前本地目录未找到以下六份完整包；不是证明用户历史文件丢失）
|档案|历史 SHA256 / 核验依据|
|---|---|
|BOF_Matched_Composition_Full.zip|117eba6c84c5068e5a3c0797866530052a4a2488a863b05c4ed47bc747fe0fb4|
|BOF_Robustness_Audit.zip|31536cd64a13665e500a8f1deb314f546ff2f2161971cbe7160a6c7f2187882a|
|Fixed_Residual_Diagnostic.zip|报告有协议、脚本及CSV/manifest单文件hash；未见整包hash，恢复后逐项核对并新增整包hash，不猜|
|BOF_Stage_Intervention_Falsification.zip|4a2fef342080996cd0ccddb5444249d5d4422edd330e503a71ff92fbaf812115|
|Deployment_Screen_Falsification.zip|5600645674f45da5ec7ea5d50096393963c3479a610c2638099725d64f599378|
|Alignment_Constraint_Falsification.zip|e2bc745d904b3dc0732939bfe3000be3edff5df8a5880e2591e29a6bd635c9f3|

以上为六份（完整组成+稳健性+固定基准+阶段干预+全局筛选+阶段筛选）。本地仅发现早期BOF_composition_research_2026-12-08.zip及对应缓存和代码，非最新全网格，不能替代六份包。历史包hash来自报告，未重算。先由作者从历史对话/本地下载恢复原档；缺失则按已核实脚本重建，记录新旧差异；不能由汇总表伪造逐行结果。授权范围内同步代码、协议、清单和适宜共享的衍生输出，不直接上传原始工业文件。必要时采用受控私有存储。

## 4. 环境与随机性
A 原始refocus：Python 3.12.16，Linux x86_64 glibc2.41；scripts/requirements-refocus.txt 已存在，numpy==2.3.5 scipy==1.17.0 pandas==2.2.3 scikit-learn==1.8.0 python-calamine==0.10.0 pyxlsb==1.0.10 xgboost-cpu==3.4.1 pytest==9.2.0。
B 后续组成/稳健性/诊断：Python 3.13.5，numpy 2.3.5 scipy 1.17.0 pandas 2.2.3 scikit-learn 1.8.0 pyxlsb 1.0.10；稳健性记录numba 0.65.1，阶段投影也依赖numba；各历史包恢复后核实具体版本及numba/llvmlite等间接依赖。不是已完成统一环境锁。
已有种子20261208：refocus 5000次单位重采样、Zenodo五折、阶段随机置换每合格比较100次、L1/L2 500组合成数值验证（非工业样本）；XGB random_state=320。穷举、按排序及等间距取样本身不使用随机划分。保留原算法和种子，不统一改历史值。其他未证实的随机调用需读恢复代码审计；固定BLAS线程1（原refocus和稳健性脚本有设置）、记录操作系统、CPU/BLAS、pip freeze、哈希、线程数、随机调用、排序和float容差；分别建立两个锁文件，图表环境单独锁定。不得假称精确字节复现；浮点比较依原审计容差，分类和计数须一致，不符则记录原因并暂停验收。

## 5. 正文图表生成映射（下列新路径为建议，尚未实现/执行）
统一新增 paper_artifacts/{scripts,figures,tables,figure_data}/（不覆盖历史图）；每个图由真实文件读取，不用手工录入汇总数或模拟补缺。建议 build_all.py 与 manifest.json；输出SVG/PDF及必要PNG，图数据CSV、可追踪表源。
|V2提纲图|输入|建议脚本/输出|
|---|---|---|
|F1 冻结模型与因果时钟|PRIMARY_EXPERIMENT_PROTOCOL.md及分组表|scripts/fig01_design.py -> figures/fig01_design.svg|
|F2 原始双域增益|results/refocus/summary.csv、units.csv.gz、gates.csv；分别画留一/固定划分与方向/气体|scripts/fig02_transfer.py -> figures/fig02_transfer.pdf|
|F3 组成敏感性|sensitivity_pairs.csv、sensitivity_groups.csv、full_groups.csv、joint_source_target.csv；保留全部可比组成及等行数对照|scripts/fig03_composition.py -> figures/fig03_composition.pdf|
|F4 A/Q及半幅|sensitivity_pairs.csv（AT,QT,halfT），固定基准pairs.csv分面|scripts/fig04_alignment.py -> figures/fig04_alignment.pdf|
|F5 工况权重|阶段干预contrasts.csv、sham.csv、summary.csv|scripts/fig05_stage.py -> figures/fig05_stage.pdf|
|F6 筛选覆盖与有害接受|全局与阶段各自matched_coverage.csv、policy/summary.csv；方向、气体、模式分层|scripts/fig06_screen.py -> figures/fig06_screen.pdf|
表号初稿与提纲不一致，最终统一：提纲T1炉次与计量来自metrology、元数据；T2正式门控来自gates/summary；T3全组成及稳健性来自sensitivity/full/joint；T4固定基准来自pairs/groups/summary；T5工况来自contrasts/sham/summary；T6筛选来自两套matched_coverage和bounds/summary。建议 scripts/build_tables.py 生成 tables/table01..06.csv 及LaTeX。附录输出完整分组、逐炉风险、失败记录、偏离与数据权限说明。每项记录输入文件hash、脚本commit、筛选/排序规则和输出hash。
未核实存在可生成上述六幅正式论文图的完整统一入口；提纲明确尚未生成。历史图不直接作为新稿图。

## 6. 验收与实施顺序
P0恢复六份档案并核对hash；作者并行处理数据权利。P1在独立干净目录建立两套环境；对BIFF12快速读取与pyxlsb完整相关数值、空值及顺序核验；重跑原始比较和344任务，核对因果前缀、角色不重叠、唯一键、D=rb-rf=2A-Q、原协议门控0/4、6880/35680/1280、3199/2489/710/311；保留原始失败日志。P2重跑稳健性（3240/440/159；100、98、4/300及X-only18/60）、固定基准（1440/7680及22/60等原记录）、工况修正全流程（3840/13700、4/52和4/85，原门槛未通过）及两类筛选（873/648、236/393、317/507、286/383、291/408）；不要为匹配数值更改统计口径。P3用验证输出自动生成正文图表与附录；自动对照稿件所有数字；保留正、负及未确认结果。P4由未参与拟合的第三方按文档在授权环境复跑，保存日志、差异报告及验收签字；原有数据的计算复现不等于新数据独立实证确认。未获权利不公开原始数据/受限衍生数据；未通过不宣称完全可复现或投稿就绪。

责任：作者恢复历史包、取得合法使用与发表/受控复现权限；代码整理、重跑、测试、图表自动化由科研计算流程负责；第三方复现须真实独立参与者。此次仅新增清单，未恢复缺失历史包、创建运行环境或图表生成代码，不改变旧稿、协议、main、旧竞赛仓库或冻结分支。
