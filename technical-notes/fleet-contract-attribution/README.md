# 跨期机队引进量与采购合同归属

[中文技术短文](contracts-zh.pdf) · [English technical note](contracts-en.pdf) · [双语共用源码 / Shared source](note.tex) · [月报数据与原文链接 / Ledger and source links](checks/东航逐月.csv)

中国东航 2025 年月报列出四架 C919 引进，分别为六月一架、十一月两架、十二月一架。若允许其他来源且交付可早于入列，归属于 2023 年增订协议的数量可取 **0 至 4 的每个整数**。加入次年一月月报可以加强上年末存量约束，依赖同一上游的两份报告仍可能同时失去依据。文中说明哪些额外的交付或跨年存量证据可以缩小该范围。本文不提供审计或鉴证意见。

China Eastern reported four C919 fleet entries in 2025. With unrestricted other sources and delivery allowed before entry, **every count from 0 to 4** is possible for the September 2023 agreement. The note derives exact bounds given the complete delivery sequence and two independent caps on cross-year flows. The evidence model allows reports to share a source. It gives no audit or assurance opinion.

## 离线复算 · Reproduce offline

在本目录运行。Use Python 3.10 or later with the standard library.

```text
python -I -B -S -X utf8 check.py
```

程序核对台账中的 14 个原文链接与参考文献是否一致，不下载公告。分别对 13 份和 14 份记录的 8,192 和 16,384 种缺报组合枚举存量路径，检查四次引进的 16 种标签分配，再用 35,721 组小规模输入核对归属界，其中 5,250 组不相容。成功时末行显示 `All offline checks passed.`。

The runner compares source links locally, without downloading or authenticating reports. It checks all report subsets, 16 assignments to the four slots, and 35,721 small matching instances, including 5,250 infeasible ones.

## 编译 · Build the PDFs

```text
tectonic --untrusted contracts-zh.tex
tectonic --untrusted contracts-en.tex
```

两份入口共用公式、证明和表格。已缓存 TeX 资源时可加 `-C`。Both entry points load `note.tex`. Chinese typesetting uses SimSun and SimHei or Fandol. With TeX resources cached, add `-C` for offline compilation.
