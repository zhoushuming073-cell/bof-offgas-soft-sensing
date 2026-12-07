# 论文成果产出流水线 / Paper Production Pipeline (`Manuscript V0.1`)

建立日期：2026-12-07  
当前版本：**`Manuscript V0.1 — Research-in-Progress Edition`**（2026-12-07 交付）  
分支：`paper-production`  
研究快照起点：`3da38a43db97c7ca4c3eaaba1dcf65aff4798a4f`（`research/stage25-bounded-channel-drift`）  
跨分支全项目审计基线：`f6f524c5c6e6fdef321a24e16ea078cc8a5f5063`（`main`）及只读原竞赛归档 `zhoushuming073-cell/B-APMCM@f616de9282ca580b4ab53f272dbfa165c38e37e9`

## 定位

本分支用于把科研成果整理、表达、编译、审阅及交付为学术论文。它不是科研主战场，不以在此新增研究阶段、探索性模型或证伪实验为目标。继承的研究文件是可追溯的工作基础，不代表所有理论已证明或所有结果已获独立验证。**当前版本为 `Manuscript V0.1 — Research-in-Progress Edition`，尚未建立无条件 SCI 二区接收成熟度或独立新炉次工业验证。**

## `Manuscript V0.1` 交付目录与文件清单

| 路径 | 核心交付物与说明 |
| --- | --- |
| `manuscript/main.tex` | 第一版完整可编辑英文 LaTeX 论文主稿（统一聚焦配对平方损失增量风险差 $\Delta = \mathbb{E}_T[(Y-b(X))^2 - (Y-f(X,S))^2]$ 主线） |
| `math/appendices_proofs.tex` | 数学附录 A--D（Proposition 1--7 与 Theorem 1--3 完整证明及与 Stages 10--26 的严格范围边界） |
| `math/Symbol_and_Theorem_Ledger.md` | 全文统一数学符号表、假设、命题/定理状态与最近文献边界台账 |
| `figures/generate_figures.py` | 一键可复现论文绘图脚本，导出 `fig1`--`fig6`（`.pdf` / `.svg` / `.png` 三格式）及 `figures/source_data/*.csv` |
| `tables/generate_tables.py` | 一键可复现表格生成脚本，导出 `tab1`--`tab6`（`.csv` / `.tex` 双格式） |
| `references/references.bib` | 经核验的 47 条 BibTeX 文献库及逐条核查台账 `Citation_Verification_Ledger.md` |
| `build/build_paper.sh` | 一键可复现编译脚本（含 `Makefile`、`build_docx.py`、`BUILD_INFO.md`、`compile_v0.1.log`、`bibtex_v0.1.log`、`docx_audit.json`） |
| `deliverables/Manuscript_V0.1.pdf` | 实际通过 `pdflatex + bibtex` 完整编译并经版面核验的论文成品 PDF（0 错误，0 未定义引用） |
| `deliverables/Manuscript_V0.1.docx` | 原生可编辑 Word 论文成品（含 `668` 个可编辑段落、`1,815` 个原生 OMML 公式 `<m:oMath>`、`6` 张原生 Word 表格 `<w:tbl>`、`6` 幅高清嵌入图件；严禁整页截图替代） |
| `reviews/Research_Selection_and_Open_Issues.md` | 全项目科研审查、主线选择与拆分论证（含 `main` 与 `stage25` 分支分歧调和、候选论文 #2 路线图及正式投稿前置阻塞门槛） |
| `reviews/Evidence_Traceability.md` | 全项目证据溯源总账（数据不可访问缺口说明、公开 BOF 文献潜在同源风险披露、全部命题/定理/图表/失败实验到源码与 commit SHA 的精确映射） |

## 一键复现构建命令

在仓库根目录执行：

```bash
# 使用已生成的图表资产直接编译 PDF 与原生可编辑 DOCX（含 OOXML 结构自动审计）：
bash paper/build/build_paper.sh

# 从已提交实验结果完整重跑全部 6 张表格、6 幅图件（含 Stage 4 50,000 条轨迹蒙特卡洛压力测试）并重新编译 PDF 与 DOCX：
bash paper/build/build_paper.sh --regen-assets
```

## 工作边界与同步规则

- 研究分支负责问题提出、文献定位、数学证明、实验、代码、纠错与证伪；本分支负责引用、组织和表达已取得的研究证据，以及编译、编辑和交付。写作发现的实质性科研问题回到科研分支处理。
- 科研分支的成果按需要选择性同步到本分支，记录来源 commit SHA、文件路径、适用假设和证据状态。不默认合并所有探索性修改，不将写作修改反向自动合入研究分支。
- 图表和数字均可追溯至确切实验版本；完整保留失败实验及证据限制，明确区分已证明结论、条件性结论、数值诊断、历史复盘与待验证结果。不为写作完整性补造结论、引文、作者信息、数据或实验。
- 论文版本记录源稿、图表、模型和引用版本；保存可编译环境说明、构建命令和最终输出，清理无意义 TeX 临时缓存文件；未经许可不上传原始受限数据（`Data.zip` 仅以 SHA-256 哈希引用）。
- `main`、`research/stage25-bounded-channel-drift` 和原竞赛仓库 `B-APMCM` 不因本流水线修改。正式投稿或发布由用户另行决定。
