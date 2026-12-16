# 放宽校准上限的代价：有限面板中越界个数的精确边界

[论文 PDF（英文，18 页）](paper.pdf) · [LaTeX](paper.tex) · [23 条文献](references.bib) · [数据出处和许可](SOURCE_GUIDE.md) · [复现入口](verify_final.py)

**本轮结论：有限面板统计方法稿通过内部复审；不支持写成转炉在线性能验证论文。** 三份内部评审分别检查数学、近邻文献和证据。内部独立复核不是外部同行评审，也不能证明全球首创、保证录用或指定期刊分区。作者署名、责任认领、数据再发布权限、利益冲突与 AI 使用披露仍需人类作者在投稿前处理。

## 论文到底解决什么

同一校准量只能用少数有标签的周来拟合，再作用于其余周。**如果放宽拟合上限，最坏能有多大概率让至少指定数量的未标注周误差变大？** 概率针对事先固定的有限面板和抽样设计；不是未来新周的发生率。论文里“越界”按单位的平方误差相对基线**严格超过**给定容忍幅度定义；不限制误差本身有多大。

均匀地从 24 周中抽 4 周、其余 20 周中至少 8 周越界，在正容忍度下：

| 校准上限规则 | 最坏越界事件数 / 10,626 种抽样 | 概率 |
|---|---:|---:|
| 固定取样本最小上限 | 1,820 | 17.13% |
| 仅当 4 个中有 3 个逆向时改用第二小上限 | 3,422 | 32.20% |

全逆向样本不校正。在只按逆向数预先指定正整数秩且秩非降的 35 张表中，第二行是代价最低的非恒定表；若风险预算为 20%，只有第一行合格。换成两段各抽两周，第二行的最坏概率变成 49.49%。这既不是实测事故率，也不是放宽规则一定更好的证据。

- **理论增量。** 固定每个单位真实的两组预测向量后，同一组未知实数参考值即可同时达到所有抽样、秩表和事件阈值的联合符号与秩判据（固定容忍度）。因此只需最大化同一个符号序列的计数，并能精确算出首次单调放宽的价格。固定秩概率律、一般动态规划、极小极大原理、审计线性规划及两输出维数和不作为原创主张。
- **可证伪边界。** 将容忍度直接置零、先固定标签取右极限再优化、先优化再取右极限，第二行的极值分别为 1,820、3,338、3,422，不能交换顺序。还证明了等预测差能量、非零平行残差下的动态范围阈值；不能把它当作已测得的工厂参数。
- **实证反例。** 意大利城市 CO 档案中，至少 8 周越界不可能，但 8,855 次抽样（83.33%）仍有至少 1 周越界。8 种公开数据配置中 5 种未触发放宽；伦敦的通道换算重复使用记录。10 炉比赛数据先前已参与研发，只重放已有统计量，没有新增独立炉次，不能证明设备机理、工业安全或前瞻精度提升。

## 怎样复核

请保留同级文件夹 [adaptive_panel](../adaptive_panel/)（原始冻结证据）与 `panel_final`。当前目录只读前者；复现器在临时目录重建图表与论文。建议 Python 3.12、虚拟环境，禁止 `python -O`。完整版需要数分钟及标准 TeX Live（含 pdfLaTeX、BibTeX、microtype、caption、booktabs、hyperref 等）；基本核验不需 TeX、联网或优化器。

```sh
cd panel_final
python -m pip install -r requirements.txt
python -B verify_final.py
python -B verify_final.py --full --build
```

核查公开原文件时，先看 [来源说明](SOURCE_GUIDE.md)，按条款取得约 522 MiB 的 8 个文件，再加 `--raw`。下载工具校验 SHA-256，不覆盖已有文件；核验器自身不联网。

```sh
python -B fetch_public.py ../raw
python -B fetch_public.py ../raw --download
python -B verify_final.py --full --build --raw ../raw
```

同版本渲染环境可加 `--strict-binary`，要求论文和图逐字节一致。不同平台、字体和 TeX 发行版会改变二进制表示；表格、数值、引用及结构核查不因而取消。冻结环境为 CPython 3.12、NumPy 2.3.5、pandas 2.2.3、Matplotlib 3.10.8、pdfTeX 1.40.26、BibTeX 0.99d。校验清单见 [MANIFEST.sha256](MANIFEST.sha256)。手工排版仅需本目录中的 `paper.tex`、`references.bib` 与 `figures/`；运行 pdfLaTeX、BibTeX、再两次 pdfLaTeX。

## 证据和修订记录

| 审查 | 首轮独立报告 | 完稿后的交叉核查 |
|---|---|---|
| 数学 | [原论证、独立枚举、浮点反例](math_review.md) | [对照复审、精确版本散列](math_check/final_review.md) · [严格判界](math_check/exact_arbiter.py) |
| 文献与学术增量 | [近邻对照和适用范围](lit_review.md) | [逐条核引与终稿复核](lit_check/final_review.md) · [六单位反例和图表核对](paper_check.py) |
| 证据与复现 | [范围和原始核查](evidence_review.md) | [重拟合脚本](source_check.py) · [误差记录](source_check.json) · [图表生成](exhibits.py) |

8 个原始公开文件独立重拟合，核对 142 行目标单位统计量；精确算术重放 2,156 行性能记录、1,600 行尾部或均值及 110 个时序切分。以上含数据复用，不是独立样本数。浮点反例说明，一般输入不能只凭舍入后相等断定未越界；本稿的已发布计数另经严格算术核对。

补充推导：[两种极限](lit_check/zero_limits.md) · [短窗口计算](lit_check/short_window.md) · [受限动态范围的一般化](math_extension/theorem.md) · [独立反例与范围复核](lit_check/range_review.md)。补充材料的拓展不与正文主张混同。

本轮只向独立分支新增 `panel_final/`，不替换原研究。[冻结基线](https://github.com/zhoushuming073-cell/bof-offgas-soft-sensing/tree/4231b0d947e1716afa929fb01e669a59004643b2/adaptive_panel) · [放行后 17 页初稿](https://github.com/zhoushuming073-cell/bof-offgas-soft-sensing/tree/80a79db20961a084277e5956c800e599c9bc04ea/panel_final) · [18 页复审稿](https://github.com/zhoushuming073-cell/bof-offgas-soft-sensing/tree/59269a69bf06c1e64f8486c50c3a3624ef4f51d8/panel_final)。复审后的最后一处修改明确：“越界 1 至 h−1 次”不代表每次损失较小，两份终审记录均已复核该句。原始与中间稿仅供追溯，阅读以本目录 [paper.pdf](paper.pdf) 为准。

- TeX SHA-256: `3b49c0dd8962041d65009188819b8e8ed8859bc58607677c26a062986f54a440`
- PDF SHA-256: `31e25083fbdbf5b670b69edd4c4a324af73d122029277f6ada04a15899c90ce8`
