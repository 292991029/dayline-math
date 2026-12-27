# 离散集合竞价的联合量价可达集

[中文论文](auction-zh.pdf) · [English paper](auction-en.pdf) · [中文源码](auction-zh.tex) · [English source](auction-en.tex) · [复算说明 / Replication notes](REPRODUCE.md)

只看到一个时点的汇总数据，追加一笔假设限价单后，哪些获配量和全场价可以同时出现？表 1 的例子中，**成交 1,999 股的支出比成交 2,000 股多 9.98 元**。两种结果来自不同的相容旧簿。论文给出联合可达集、费前成交金额的紧界，以及双边申报单位造成的离散缺口。

**Joint fill and price outcomes in discrete call auctions.** A single snapshot may support several books. In Table 1, buying 1,999 shares costs CNY 9.98 more than buying 2,000. The paper determines which fills and clearing prices can occur together, including gaps created by lot sizes on both sides.

## 复算表 1 · Reproduce Table 1

在本目录使用 Python 3.10 或更新版本。Use Python 3.10 or later with the standard library.

```text
python -I -B -S -X utf8 code/opening.py
```

两种定价口径下，每种都检查 278 本合成委托簿。输出中的 `(1999, 2)` 和 `(2000, 1)` 分别表示获配股数与相对于 10.00 元的价档，每档 0.01 元。

Under each pricing convention the program checks 278 synthetic books. Each output pair gives filled shares and the price offset in ticks of CNY 0.01 from CNY 10.00.

## 全部检验与编译 · Full checks and typesetting

```text
python -I -B -S -X utf8 check.py
tectonic --untrusted auction-zh.tex
tectonic --untrusted auction-en.tex
```

第一条命令比较两稿的公式、标号和引用，并执行六组检验。最后两条分别编译两种语言的 PDF。中文优先使用宋体、黑体，缺失时改用 Fandol。已缓存 TeX 资源时可加 `-C`。

The first command checks both sources and runs six offline suites. The last two build the PDFs. Add `-C` if the TeX resources are already cached. Neither reading the PDFs nor running the Python checks requires TeX or network access.

## 适用范围 · Scope

模型要求原匹配量为正，未匹配量须带方向且只计原虚拟价上的余量。旧簿与价带固定。算例均为合成数据，没有历史开盘样本或实际执行保证。

The model requires a positive initial match and the signed residual at the indicative price. The book and eligible band stay fixed. All examples are synthetic. The results provide no execution guarantee or return estimate.
