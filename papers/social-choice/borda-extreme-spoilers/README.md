# 完整选票下 Borda 委员会选举中的极端扰乱者

| 稿件 | 中文 | English | 数学源 |
|---|---|---|---|
| 主文 | [中文版](spoilers-zh.pdf) | [English](spoilers-en.pdf) | [main.tex](main.tex) |
| 三席九人补充证明 | [中文版](three-nine/three-nine-zh.pdf) | [English](three-nine/three-nine-en.pdf) | [note.tex](three-nine/note.tex) |

固定一组选票，每次从原名单单独删除一名落选者。主文解析证明一般极端扰乱者人数上限、单席四人和二席六人的最少票数与最优矩阵分类。图 1 给出二席六人的未递补关系。推论 1 的严格多数结论排除 14 票的一胜两平例。17 票时三次重选分别由 B、C、A 获胜，W 均居第二。

[三席九人的证书与选票说明](three-nine/README.md) 只处理 00 体制。七场均要求分界差至少为正整数 r，分界两侧各自允许同分。最少票数在 r = 1 时为 44，在 r ≥ 2 时为 2⌈187r/9⌉。没有进一步分类三席最优矩阵。核验使用两套程序和共享证书。主文证明不依赖求解器或补充计算。

## 离线复算

从完整解压目录运行，建议 Python 3.10 及以上版本。命令禁用第三方包，不加优化开关。

```text
python -I -B -S -X utf8 check.py
python -I -B -S -X utf8 review_cases.py
python -I -B -S -X utf8 check_four.py
python -I -B -S -X utf8 check_size.py
python -I -B -S -X utf8 three-nine/verify.py
python -I -B -S -X utf8 three-nine/crosscheck.py
```

分别以 Tectonic 编译根目录的两个 spoilers 入口和 three-nine 目录的两个 three-nine 入口。图形由 TikZ 绘制。英文稿使用 amsthm，中文稿可用 XeLaTeX 与宋体或 Fandol 字体。字体和宏包版本会影响分页。`check_four.py` 枚举四名候选人时满足必要条件的成对计数，直接求出分差一和二的八个最小值，再以表中选票验证可达性。它还核对最小值处的矩阵类数。一般分差的结论依赖正文的证明。

## English guide

The main proofs are analytic. The separate three-seat supplement relies on integer certificates in regime 00. Run the six commands above from the extracted directory. To compile, use `tectonic --untrusted spoilers-en.tex` and `tectonic --untrusted spoilers-zh.tex`. Change to the three-nine subdirectory for the supplement. The script `check_four.py` independently enumerates pair counts at gaps one and two without assuming a winner map. It checks the eight minima and the unique matrix class in each case against the ballots in the paper.
