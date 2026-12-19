# 中文作者投稿说明与内部审校备忘录

> **重要隔离声明**：本备忘录仅面向论文真实作者供投稿决策、信息补全与质量溯源使用，**切勿上传至期刊投稿系统**。正文、摘要、关键词、图表、附录、在线补充材料、Cover Letter、Highlights 及可复现代码包均已执行严格的去痕迹核查，不含任何内部工作流、仓库/分支名、分区表述或审校过程信息。

---

## 一、目标期刊筛选依据与投稿规范对齐

### 1. 首选目标期刊：*Technometrics*

- **出版与主办**：American Statistical Association (ASA) 与 American Society for Quality (ASQ) 联合主办，Taylor & Francis 出版。
- **分区与影响力**：2025 年中国科学院期刊分区表工程技术大类 **二区**（统计学与概率论小类一区）；JCR Q1（Impact Factor 2.6，5 年 Impact Factor 3.8）。
- **费用与评审模式**：传统混合出版（无强制 APC 版面费）；**双盲同行评审（Double-Anonymized Peer Review）**。
- **学术契合度**：*Technometrics* 核心定位为“由物理、化学与工程科学问题驱动的统计方法学与质量工程研究”，历来高度重视精确有限样本统计理论、次序统计量与过程/传感器校准审计、诚实交代适用边界以及提供高质量可复现代码包。本文围绕有限传感面板上的自适应截断校准与精确违约尾风险，结合四大公开环境/实验室气敏传感网络及高炉烟气双气回放审计，契合度最高。
- **排除其他候选的理由**：*Statistics and Computing* 已全面转向金色 OA（需支付高额 APC）；纯数理统计顶刊偏重渐近与泛函分析而对跨传感网络实证诉求弱；偏传感硬件期刊（如 *Sensors and Actuators B*）则难以容纳完整的组合动态规划、短窗整数多项式约简与四相区相位图证明。

### 2. *Technometrics* 官方投稿规范实测核对

| 规范项目 | *Technometrics* 要求 | 本稿实测状态 |
|---|---|---|
| 纸张与版式 | US Letter（8.5 × 11 in），1 in 页边距，图表嵌入式排版 | US Letter（612 × 792 pt），1 in 页边距，NewTX 11pt 衬线体，6 图 4 表全内嵌 |
| 正文总页数 | 建议不超过 30 页（含图表、附录与参考文献） | **30 页**（参考文献恰好收尾于第 30 页下半页，无孤立尾页） |
| 摘要 | 独立成段，≤ 200 词，不含引文键，极少公式 | **194 词**，0 引文键，正文与 Title Page 逐字一致 |
| 关键词 | 3–6 个，按字母排序，不与标题词重复 | **5 个**（`Distribution-free inference; Minimax regret; Order statistics; Sampling without replacement; Sensor transfer`），与标题词 0 重叠 |
| 参考文献格式 | ASA 作者–年份制，完整期刊名，含 DOI | `natbib` + 修复版 `asa_techno.bst`（解决 `chicago.bst` 对 `2026a/b/c` 的年份截断问题），32 条文献 0 警告 |
| 独立矢量图 | 建议提供高质量 EPS/PDF 矢量图，字体嵌入，无透明度伪影 | `figures/fig01_mechanism`–`fig06_activation_support` 全套双格式（`.pdf` + `.eps`），纯不透明色盲友好配色，0 PostScript 警告 |
| 双盲卫生 | 盲审 PDF 与代码包不含作者、单位、用户名、路径或元数据 | `manuscript_blinded.pdf` 与 `supplement_blinded.pdf` 的 `Author`/`Creator`/`Producer` 全空；匿名 ZIP 不含 `__pycache__` 或主机路径 |
| AI 使用披露 | 按 Taylor & Francis 政策在 Disclosure Statement 中简明披露 | 已在正文及 Title Page 的 `Disclosure Statement` 保留合规声明 |

---

## 二、交付物清单与 ScholarOne 上传对应表

所有交付物位于独立分支 `paper/adaptive-panel-sci-submission` 的 `submission_package/` 目录下（原有 `main`、`research/adaptive-panel-final-audit`、`panel_final/`、`adaptive_panel/` 及 `B-APMCM` 仓库均保持原样未修改）：

| 文件路径 | 用途说明 | ScholarOne 上传栏位建议 |
|---|---|---|
| `submission_package/manuscript/manuscript_blinded.pdf` | 盲审正文 PDF（30 页，含 6 图、4 表、Appendix A–B 与 32 篇文献） | **Main Document (Anonymized)** |
| `submission_package/manuscript/title_page.pdf` | 独立非盲审标题页（1 页，**需作者填写真实信息后重编**） | **Title Page (Not for Review)** |
| `submission_package/manuscript/manuscript.tex` 等源码 | 完整可编译 LaTeX 源码（含 `title_page.tex`、`references.bib`、`asa_techno.bst`、`tables_generated.tex`、`Makefile`） | 录用/修回或按需打包上传 LaTeX 源文件 |
| `submission_package/figures/fig01_*.{pdf,eps}`–`fig06_*.{pdf,eps}` | 6 幅独立期刊级矢量图（PDF 与 EPS 双格式） | **Figures**（若系统要求逐图上传，优先传 `.eps` 或 `.pdf`） |
| `submission_package/supplement/supplement_blinded.pdf` | 盲审在线补充材料 PDF（10 页，含 Sections S1–S5 与 Tables S1–S5） | **Supplemental Material (For Review)** |
| `submission_package/code/reproducibility_package.zip` | 匿名化离线可复现代码与冻结配对二阶矩压缩包 | **Supplemental Material — Code/Data (For Review)** |
| `submission_package/editorial/cover_letter.pdf`（及 `.tex`/`.md`） | 致主编 Cover Letter（2 页，**需作者填入日期与真实联络信息后重编**） | **Cover Letter**（可上传 PDF 或粘贴 `.md` 正文） |
| `submission_package/editorial/highlights.md` | 5 条亮点（每条 ≤ 85 字符，供系统可选栏位或宣传使用） | 可选栏位（*Technometrics* 非强制，视提交页面提示选用） |
| `submission_package/editorial/submission_checklist.md` | 英文投稿核对清单 | 供作者上传前逐项勾核（不上传） |
| `submission_package/AUTHOR_MEMO_ZH.md` | 本中文作者说明与审校备忘录 | **仅供作者内部留存，严禁上传** |

---

## 三、相对 `research/adaptive-panel-final-audit`（`panel_final/`）成果的学术重构与深化

本文所有实证数据、冻结配对二阶矩及精确有理根式验证完全忠实于 `panel_final/` 已审计结果，严禁任何数据伪造或夸大创新；在此基础上围绕国际统计方法学期刊标准完成了系统重构与理论深化：

1. **重构独立学术叙事与清晰应用边界**：明确界定本方法服务于“固定监测面板上的无放回随机子集审计”（如归档实物化验、延迟实验室复测、预排班移动参考站核查），并与“仅可观测最早时间前缀的前瞻序列实时预测”划清边界；同时在 Section 2 定位了 $k \ll p$ 极小样本预算下标量门控混合相对多参数校准迁移（如 PDS）的适用场景，并严谨辨析了相对容忍度 $c B_i$ 与绝对容忍度 $\tau$ 在必要性与可达性上的差异。
2. **理论体系的完备化与直观化**：
   - **Theorem 1（同时可达性）** + **Remark 1**：精确刻画单组实值参考向量在固定预测流下同时对全部抽样、秩表与阈值达界，并严格证明了截断池化均值（capped mean）在多记录正交解耦下的同时可达性与单记录等 $Q_i$ 情形下的不可达性。
   - **Section 3.1（双重投影公共边界障碍）**：完整区分并程序化验证了两种 6 单元反例——（i）固定 rank-1 在 $d = k + 1 = 5$ 下由全逆向停机（$r(k)=0$）触发的障碍；（ii）自适应 \rn{1112} 在 $d = k = 4$ 且保留最小 cap 单元 1 时仍由 $a=3$ 升秩触发的更强障碍。
   - **Theorem 2 & Proposition 1**：给出固定 $d$ 下 $O(n^2 + n k^3)$（全 $d$ 至多 $O(n^3 k^2)$）精确整数运算复杂度与 $O(k \log n)$ 位宽分析、反向 DP 对偶上势认证，以及短窗单步 $1 \to 2$ 表在边界 $\tau = k$ 与 $\tau = 1$（解释 \rn{1222}/\rn{2222} 同为 $5{,}460$）的闭合解析。
   - **Theorem 3（正单调松弛最小代价）**：正文呈现主证明，Appendix A 完整证明满逆向前缀最优性（全文及附录统一前缀逆向计数符号 $d_-$）。
   - **Proposition 2、Theorem 4 & Corollary 1**：推导零容忍三包络 $Z_d \le L_d \le U_d$ 及严格分离充要条件；完整证明等 $Q_i$、平行有界残差斜率比 $R$ 下的四相区相位图（`0 / T / B_1 / B_0`），明确突出核心工程洞察——在常见小容忍度 $c = 0.01$ 下，超过 95% 的松弛惩罚（$1{,}820 \to 3{,}338$）在任意微弱异质性 $R > 1$（如 $R = 1.1$）即被解锁，而仅有顶部 84 抽样增量需要极端分离 $R > 1{,}616$；并将 Corollary 1 在 $c^* \approx 0.605$（$K_{\min} \approx 44.97$）的非单调遍历明确定位为结构机理洞察。
3. **补强实证多目标证据与负结果诚实呈现**：
   - 新增正文 **Table 4**（三大活跃伦敦面板上 `Rank-1 minimax`、`Relaxed 1112`、`Rank-1 capped mean`、`Cap only` 的完整多目标对比），直接揭示关键负结果：在 3 个可激活 \rn{1112} 的面板中，有 2 个（原始 London $5\to 3$ 与换算 London $3\to 5$）采用 \rn{1112} 反而**同时恶化平均 MSE 增益、违约数与下行损失**；仅在温和正向混合面板（换算 London $5\to 3$）上换取微弱增益提升（$+0.0368$）并以 $+50$ 违约代价为交换；同时明确划分了比较器适用机制（极端负迁移下 `Capped mean` 更激进停机占优，温和混合正向迁移下如 Rouen ASE12 与换算 London $5\to 3$ 则 `Rank-1 minimax` 占优，而 `Cap only` 始终违约最多）。
   - 新增补充材料 **Table S4**（全部 8 组公开传感面板的 $Q_{\max}/Q_{\min}$、中位残差对齐度 $A_i^2/(B_i Q_i)$ 与 cap 分布区间诊断）以及 Table S2 的 `\rn{1112}` 增益列。
   - 在 Section 8.4 与 Supplement S4 显式给出并证明双气固定 rank-1 “任一气体违约（Either）”精确上界 $2\binom{n-h}{k} - \binom{\max(0,n-2h)}{k}$，并以具体抽样 $\{\mathrm{B1},\mathrm{B2}\}$ 与 $\{\mathrm{B2},\mathrm{B4}\}$ 阐明 $6\mathrm{C}\to 6\mathrm{B}$ 在 $h=2$ 时 `Distinct`（$2/6$）高于 `Either`（$1/6$）的原因，同时诚实保留 BOF 十炉复用局限（仅作多输出边界示例）。

---

## 四、六位独立子代理审计与全页视觉核查闭环汇总

本次成稿严格执行了多角色独立审查与两轮闭环修订：

1. **科研可视化专家（`viz_specialist`）**：重新设计并审校全部 6 幅矢量图，移除全部导致 EPS 栅格化警告的 `alpha` 透明度设置（改为预混纯不透明色盲安全色板），加宽 Fig 2 左边距，统一 Fig 3 的 `Min K = 44.97` 与 `T = 1,820` 相区标注，拉长 Fig 5 Panel A 指向 `83.3% at h = 1` 的箭头并细化 Panel B 图例。
2. **数学证明审计员（`math_auditor`）**：独立复算全部定理、命题、附录证明与反例，闭环修复 7 处具体细节与 6 处隐性论证间隙（含 `s* ≈ 2.04479`、`2+2` 丢弃抽样数 `6,270` 及达界排序、Appendix A 枢纽与 `\ell+2` 分母、34 张非恒定正单调表表述、Theorem 4 与 S1.4 `T/N` 修正、`risk_bounds.py` 补全真正的反向 DP 对偶上势校验、`range_phase.py` 断言精度收紧至 `1e-6`）。
3. **文献与引文核验员（`lit_verifier`）**：逐条核查全部 32 条 BibTeX 文献的作者、年份、卷期、DOI 与许可协议；新建 `asa_techno.bst` 彻底解决标准 `chicago.bst` 将 `2026a/b/c` 截断为 `026a/b/c` 的排版缺陷；统一 `De Vito, Saverio`、核验 `10.1109/CVPR.2019.01155`、规范 arXiv DOI，并补全 CC BY 4.0 与英国 OGL v2.0 官方许可链接。
4. **母语学术英语润色员（`english_editor`）**：通读全稿优化句式紧凑度与学术语气，修正“zero-weight collapse”为更精准的“severe near-zero weight shrinkage”，清除任何口语化或非学术表达。
5. **期刊合规审计员（`journal_adapter`）**：对照 *Technometrics* 指南审查全部 PDF、源码、图表与 ZIP 包，闭环解决三项阻断卫生问题（清理内嵌本机路径的 `code/__pycache__/*.pyc`、自动化清理 LaTeX 编译残留与重复未盲审 PDF、修复 `submission_checklist.md` 中 `asa_techno.bst` 与 Table S5 编号并构建干净匿名 ZIP），同时将全部表格负号规范为 LaTeX 数学负号 `$-x$`。
6. **匿名审稿人（`peer_reviewer`）**：以 *Technometrics* 匿名审稿标准出具 4 条主要修改意见与 12 条次要意见（含增补 Table 4 与 Table S4、强化有限面板随机审计边界、突出 Theorem 4 的 $R > 1$ 实用结论、完善双重投影边界反例、补充双气精确上界推导、全篇符号统一为 $H, z', S_i, d_-, s_h$、Table 1 同时展示精确分子与百分比、修正补充材料前缀切分中“units”与 Rouen 归属描述），全部 16 项意见均已完成修改与程序化复验。
7. **逐页渲染视觉核查（43 页最终成品全检）**：通过 `pdftoppm` 渲染并逐页审阅正文 30 页、Title Page 1 页、补充材料 10 页及 Cover Letter 2 页，额外捕获并修正：正文 p.8 一处感叹号、p.16 顶部单行寡行（`\widowpenalty=10000` 消除）、补充材料方程 `(S3)` 编号下移（改为双行对齐）、补充材料 S4 中 `6C→6B` $h=2$ 计数偏差（精确对齐 Table S3 的 `2/6` vs `1/6` 并验证具体炉次组合）以及补充材料稀疏第 11 页（紧凑排版收拢至完整均衡的 10 页）。

---

## 五、正式投稿前必须由真实作者确认与填写的事项

除以下必须由真实作者亲自确认的信息外，稿件、图表、补充材料及代码包均已达到可直接投稿状态，无遗留技术事项：

1. **填写 Title Page（[title_page.tex](manuscript/title_page.tex)）并重新编译 `title_page.pdf`**：
   - 替换 `[Author 1 Full Name]`、`[Author 2 Full Name]` 等真实作者列表与署名顺序；
   - 填入真实院系、单位、城市、邮编、国家、每位作者的 ORCID 以及通讯作者邮箱；
   - 确认并填写 `Funding`（基金资助项目编号，或使用无基金标准声明）、`Acknowledgments`（致谢，若无可删除）及 `Author Contributions`（CRediT 贡献声明）。
2. **填写 Cover Letter（[cover_letter.tex](editorial/cover_letter.tex) 与 [cover_letter.md](editorial/cover_letter.md)）并重新编译 `cover_letter.pdf`**：
   - 替换 `[Date]` 为实际投稿日期；
   - 投稿当日在 *Technometrics* 官网快速确认现任主编是否仍为 **Professor Kamran Paynabar**；
   - 替换底部 `[Corresponding Author Full Name]`、职称、单位地址、邮箱与 ORCID。
3. **审阅确认 Generative AI Use Disclosure**：
   - 正文与 Title Page 的 `Disclosure Statement` 已包含符合 Taylor & Francis 规范的简明声明；请真实作者审阅并确认其与实际创作分工及所在机构规定一致。
4. **两项近期文献状态复核（投稿前或校样阶段）**：
   - `guggenberger2026`（*Econometric Theory*，当前为 Advance online publication）以及预印本 `aronow2026`、`calafiore2026`、`mo2025`：若在正式提交或校样时已分配正式卷期页码，可在 `manuscript/references.bib` 中顺手更新。
5. **工业 BOF 匿名二阶矩合规确认**：
   - 确认 `code/data/bof_paired_moments.csv` 中仅含 10 个匿名炉次编号（`B1`–`B4`, `C1`–`C6`）的聚合配对二阶矩 `(B, A, Q, n)`，不涉及原始光谱或生产机密，可随开源补充代码包公开发布。

---

## 六、离线一键复现与重新编译指令

### 1. 离线验证全部定理、反例、图表与全部 PDF（无需联网）

```bash
cd submission_package/code
python3 -B reproduce_all.py --build-pdfs
```

该命令将顺序执行 5 项精确数学与实证断言验证（含 `exact_arbiter.py`、`risk_bounds.py`、`short_window.py`、`range_phase.py`、`generate_exhibits.py`），重新生成 6 幅 `.pdf`/`.eps` 矢量图与全部 LaTeX 表格，并在零 BibTeX/LaTeX 警告校验下自动编译出 `manuscript_blinded.pdf`、`title_page.pdf`、`supplement_blinded.pdf`、`cover_letter.pdf` 及自动清理所有中间编译文件。

### 2. 修改 Title Page 或 Cover Letter 后的单独快速重编

```bash
cd submission_package/manuscript
make title cover clean
```

### 3. 可选：从四大原始公开存档端到端校验 142 行配对二阶矩

```bash
cd submission_package/code
python3 -B fetch_public_data.py ./raw_public --download
python3 -B verify_raw_refits.py ./raw_public
```

（若不加 `--download`，仅打印 8 个原始公开文件的官方 DOI/URL、CC BY 4.0 / OGL v2.0 许可与 64 位 SHA-256 校验值。）
