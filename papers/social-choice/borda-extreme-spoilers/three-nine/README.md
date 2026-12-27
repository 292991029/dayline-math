# 三席九人补充证明 · Three seats, nine candidates

[中文稿](three-nine-zh.pdf) · [English note](three-nine-en.pdf) · [共用 TeX](note.tex) · [精确下界](verify.py) · [独立复核](crosscheck.py) · [选票生成](construct.py)

九名候选人、三席、完整严格排序。每次从初始选票出发只删去一名原落选者，六次重选中都没有原委员留任。每场第三名比第四名至少多正整数 $r$ 分，允许分界两侧各自内部同分。最少票数在 $r=1$ 时为 **44**，在 $r\ge2$ 时为 **$2\lceil187r/9\rceil$**。若另要求全部得分互异，本文的下界仍是必要条件，给出的最小值未必可达。

## 读者可直接做的核对

解压后在本目录运行 Python 3.10 或更高版本。两套核验只用标准库，不请求网络，也不调用优化器。不要加 `-O`。第三条命令可将 17 换为任意正整数，输出每种完整票及其张数。

```powershell
python -I -B verify.py
python -I -B crosscheck.py
python -I -B construct.py 17
```

[44 票](profile44.txt)的每行是张数和排序。首选在左。其余五组基础票把候选人 A、B、C 写在同一个位置 Z。展开每组的票数，前半数用 ABC，后半数用 CBA。六个基础配置在七场计分中的入选分差分别全为 $1,2,3,5,6,9$。共同的六个重选名单依次为 234、134、125、356、126、123，因此能逐组相加。

| $r$ | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 最少票数 | 44 | 84 | 126 | 168 | 208 | 250 | 292 | 334 | 374 | 416 |

对 $r\ge2$，分差每加 9，最少票数加 374。不能从 $r=1$ 开始套用周期。

## 证书格式

用 Z 表示三个原委员的平均，初选和重选都保留六个落选者对原委员的平均比较次数。这里的平均无须三名原委员在票上相邻。对任意原始选举，$N_{ij}$（两个数字标签）和 $3N_{iZ}$ 都是整数。四页证明第 2 页给出约束的来源。

- [duals.txt](duals.txt) 每行第一项给出删去 1 到 6 后的六个赢家集合，余项 `行号:整数权重` 是加权和中非零的系数。每项约束均写为左侧不小于右侧。下标从零开始。候选顺序为 123456Z，所有组合按此顺序的字典序。
- 行 0–41 是 21 对的下界与上界交替排列。行 42–111 是 35 个三元组的三环下界与上界交替排列。行 112–117 是初选原委员均分对六人的优势。行 118–171 依次按删去者、重选赢家、未入选者（含 Z）排列，每行右端为 $r$。三环总和减 $d$ 和 $2d$ 减三环总和都须非负。
- [pair_bounds.json](pair_bounds.json) 只对两个例外图再列两组权重，分别留下 $N_{12}$、$N_{21}$。两向都是 $9N\ge187r$。每向分别取整很关键。
- [branches.json](branches.json) 在 $r=1$ 追加第 172 行 $-d\ge-43$。内部结点 j 表示 21 个正向比较之一或第 22 项 $d$，含 Z 的比较先乘 3。令该整数为 $x$，左右子树分别追加 $x\le k$、$x\ge k+1$。叶结点 c 是行号及非负整数权重的数组，沿途新增约束按深度编号。每片叶子都导出严格矛盾。
- 主核验器消去 21 个比较次数并检查整数常数。另一个程序对交换 A、B、C 标签后等价的九人单票逐一计分，共 $9!/3!=60,480$ 种，检验同一批加权约束，并按相邻换名独立遍历 100 万个标号图。两者共用公开证书和票表，逻辑实现不同。

数值优化用于寻找权重和票表，正确性核验只用确切的整数与有理数。外部背景见 [Brubach 等，附录 E.3](https://arxiv.org/abs/2403.03228v3)，其中两种截断票计分法与这里的完整票有别。计分体制和分差的定义见补充材料首页。

## English reproduction guide

The PDF gives the model, theorem, all six ballot profiles and the lower-bound argument. Run the first two commands above from this directory. The two checkers use exact arithmetic. One eliminates the pair counts and verifies every graph by permutations and Burnside's lemma. The other evaluates the weighted inequalities on individual ballots and traverses the orbits using adjacent relabellings. They share the certificates. The optimization software used to discover the profiles is unnecessary for verification.

The certificate indices are zero-based in lexicographic order on 123456Z. Rows 0–41 alternate pair lower and upper bounds, 42–111 alternate the two triangle bounds, 112–117 are initial gaps and 118–171 are post-deletion gaps in deletion, winner, nonwinner order. The branch trees append the electorate bound at row 172 and one row per split. The pair bounds are ordered 12, then 21.

To typeset the manuscripts, use `tectonic --untrusted three-nine-zh.tex` and `tectonic --untrusted three-nine-en.tex`.
