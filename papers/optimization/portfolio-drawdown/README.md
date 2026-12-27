# 组合回撤与同步报价 · Portfolio drawdown and synchronous prices

| 问题 · Question | 中文 | English |
| --- | --- | --- |
| A　仅有各股首、高、低、末价和原篮子的回撤条件时，事后再选持仓还有多大优势？ · When does hindsight cease to improve the worst-case drawdown? | [PDF](drawdown-a-zh.pdf) · [TeX](drawdown-a-zh.tex) | [PDF](drawdown-a-en.pdf) · [TeX](drawdown-a-en.tex) |
| B　已有完整报价表时，删去哪些观测仍能找回全部最优持仓？ · Which rows preserve the optimum and every tied minimizer? | [PDF](drawdown-b-zh.pdf) · [TeX](drawdown-b-zh.tex) | [PDF](drawdown-b-en.pdf) · [TeX](drawdown-b-en.tex) |

两篇可独立阅读。A 在所有相容路径上比较选择次序。B 固定一张表，只删行并保留首末。两文都按首行价格把部分股票的持仓价值记为现金，讨论静态估值，未模拟成交或投资回报。

**A** 的三股例中，只有两个内部时点时，事前与事后选择的最坏回撤可分别为 1/8 和零。八个内部时点起二者必然相等，八是最小统一门槛。若只给原回撤上限，n ≥ 4 时门槛为 2n+3。四股例用 11 个内部时点，10 行时两种选择的最坏损失严格不等。若要求原回撤精确取给定值，四股的门槛降到 10 行，六股及以上仍为 2n+3 行。附录 A 证明四股上界，附录 B 给出六股及以上的构造。只有五股的精确门槛仍在 12 行与 13 行之间。

**B** 的两股例中，删去中间行保留了最小回撤 3/20，却把原本唯一的最优方案变成两个并列。论文给出最坏行数的几何界、普通及加权贪心的近似比和分步压缩的样本对照。

## 复算 · Reproduction

在本目录执行以下命令。仅使用 Python 标准库，需 3.10 以上版本，保留断言。实测 Python 3.13.8。

```text
python -B -X utf8 复算/verify.py
python -B -X utf8 复算/bilingual.py
```

第一条可加 `--only A` 或 `--only B`。加 `--quick` 会跳过 A 的 98,639 组小格遍历。第二条核对双语公式、编号、文献和实验表格。各 TeX 文件独立编译，例如 `tectonic drawdown-a-zh.tex`。实测 Tectonic 0.17.0，采用 Times New Roman、宋体、微软雅黑粗体及楷体。未安装 Times New Roman 时保留 TeX 默认西文字体，未安装宋体时改用 Fandol。

| 程序 | 默认复算的内容 |
| --- | --- |
| [summary.py](复算/summary.py) · [small.py](复算/small.py) | 三股例、跨候选共用极值、随机及有限网格、独立最短路径核对 |
| [four_lower.py](复算/four_lower.py) · [four_cap.py](复算/four_cap.py) | 四股共同下界及上限口径的 11 行构造，核对 651 行、423,801 个有序对和十行时的两个精确损失 |
| [five.py](复算/five.py) · [counter.py](复算/counter.py) | 五股证书及六至八股的整数构造 |
| [exactn.py](复算/exactn.py) | 六股及七股的精确回撤构造，逐一核对 24,336 与 52,441 个有序对、两条短路径及完整路径 |
| [quotes.py](复算/quotes.py) | 支持集整数盒的两步上界、逐块构造、贪心反例和 240 张短表 |
| [historical.py](复算/historical.py) · [comparison.json](复算/comparison.json) | 逐候选有效时点对、最短行数、贪心及分步压缩 |

## B 的样本与数据范围

同一批 80 天各取两种持仓和两个目标，共 320 道删行题。最短子表合计 751 个内部行，逐候选峰谷并集合计 1168 行。原始全候选计分时普通和加权贪心分别保留 786 和 802 行。只合并重复要求时用 789 和 801 行。进一步删去被蕴含的要求后用 789 和 779 行。四种组合复用日期，不能按 320 个独立市场样本解释。

[coverage.json.gz](复算/coverage.json.gz) 按持仓分别排序 80 天，每天保留重复候选。每条记录有三项，依次为峰谷对编号、保最低值的有效对位图、保最低值和全部并列的有效对位图。编号为 `combinations(range(48), 2)` 的从零开始的字典序位置。峰谷编号 −1 表示零回撤。十六进制位图的最低位对应编号 0，全零表示无需额外条件。汇总中的 `rows` 依次列出最短、峰谷、全候选普通与加权、完全压缩普通与加权。`pairwise` 依普通和加权分别记录全候选比完全压缩少、相同、多的天数。

默认复算使用去标识的覆盖关系。分发内容不含原始价格、证券标识和日期对应表。核对筛选过程和从价格重建覆盖关系另需同一份原始归档。持有原件时可执行 `python -B -X utf8 复算/verify.py --only B --source "季度观测.json.gz"`，程序先核验输入摘要，再重建全部候选并以保留行重算回撤。[screen.py](复算/screen.py) 给出样本筛选条件。

## English guide

A treats the price path as unknown and compares advance with retrospective selection. Three stocks require eight interior observations for uniform equality. For n ≥ 4 the threshold is 2n+3 under a cap. With exact drawdown the threshold is ten for four stocks (Appendix A) and 2n+3 for six or more (Appendix B). Only the exact five-stock threshold remains open, at twelve or thirteen. The four-stock example exhibits a strict gap at ten observations under a cap. The six- and seven-stock certificates test all 24,336 and 52,441 ordered pairs in their respective bands. B takes a fixed table and asks which rows preserve the optimum and its entire set of minimizers. Both are static valuation problems. Neither study simulates trading.

Run both Python commands above from this directory using Python 3.10 or later with assertions enabled. No third-party Python library is required. Use `--only A` or `--only B` on the first command to run one paper. The second command checks mathematical and numerical agreement between the languages. Compile each self-contained TeX source with Tectonic. The Chinese sources use Windows fonts or Fandol.

The historical comparison reuses 80 dates for two holding patterns and two objectives. The ordinary and weighted row totals are 786 and 802 with full scoring, 789 and 801 after merging identical requirements, and 789 and 779 with only minimal requirements. The supplied incidence data preserve multiplicities but omit security identifiers, original prices and calendar dates. They suffice for row selection and comparisons. Reconstructing the incidences from prices requires the original archive. Finite computations check the specified instances and ranges only.
