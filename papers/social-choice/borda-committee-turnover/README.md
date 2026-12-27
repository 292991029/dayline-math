# Borda 选举中一名落选者退出能更换多少席？
## Which committee changes can one withdrawal cause under Borda?

[中文论文](spectrum-zh.pdf) · [English paper](spectrum-en.pdf) · [双语 LaTeX 源文件 / Shared source](tex/spectrum.tex) · [复算程序 / Code](code/)

21 人竞逐十席，每个分值至多九人并列。删去一名落选者，五票或七票都能让十席全换，六票却最多换九席。固定原委员会与退出者，六票可实现 184,756 份十人名单中的 184,755 份，唯一的例外是原委员会的补集。不同目标名单可使用不同的选票组合。

With 21 candidates, ten seats and at most nine candidates tied at a score, five or seven voters can replace all ten winners by deleting a single loser. Six voters can replace at most nine. Fixing the initial committee and the departing name, the only unattainable ten-member committee among the 184,756 choices is the complement of the original committee. Each attainable committee can use a different profile.

定理 1 给出任意两份名单能否先后当选的判据，定理 2 处理全员更替。附录 A 研究同余校正的频率，附录 B 列出有限复算的范围。[相关预印本的固定版本](https://github.com/292991029/math/blob/173d6ca6c2d509db3389fd65e244fcdc00df2a0a/papers/borda-turnover/borda-en.tex#L109-L115) 先求最少票数，再求该票数下的最少人数，其中定理 2 处理共同同分上限整除席位数的情形。

Theorem 1 treats prescribed committees and Theorem 2 treats complete turnover. Appendix A studies the frequency of the one-candidate correction. Appendix B describes the finite checks.

## 复算开篇例子 / Reproduce the opening example

在本目录使用 Python 3.10 以上版本，不加 `-O`。前三行询问能否十席全换，末行构造恰换九席的选票。四个例子只需标准库。

Run from this directory with Python 3.10+ and assertions enabled. The first three calls test complete turnover. The last constructs a nine-seat change. No external data or packages are needed.

```sh
python -B code/frontier.py --example 10 9 21 --votes 5
python -B code/frontier.py --example 10 9 21 --votes 6
python -B code/frontier.py --example 10 9 22 --votes 6
python -B code/overlap.py --example 10 9 21 6 9
```

`frontier.py` 的参数依次为席位数、同分上限、候选人数，票数由 `--votes` 指定。末行在这四个数后指定更换席位数。`D` 表示退出者。

The arguments are seats, tie cap, candidates and votes. The last call adds the number of replacements. `D` is the departing loser.

<details>
<summary>附录 B 的复算命令 / Appendix B checks</summary>

```sh
python -B code/boundaries.py
python -B code/audit.py
python -B code/overlap.py --limit 33 --all-through 16
python -B code/overlap.py --exhaustive
python -B code/frontier.py --spectrum 70 --limit 115 --ring 50 --compare 240 --small 16 --inverses 100
python -B code/positions.py --seconds 45
```

首项独立检查引理 10 的路径与第 11 节的提升分差。穷举与整数规划可能较慢。仅末项需 NumPy 和 SciPy，限时返回 `None` 表示未决。

Only the last command requires NumPy and SciPy. The reported solver runs used Python 3.13.8, NumPy 2.2.3 and SciPy 1.16.3. A solver timeout (`None`) is inconclusive. All computational checks cover finite ranges.

</details>

<details>
<summary>编译双语论文并从 PDF 读回选票 / Build both PDFs and recount the printed ballots</summary>

```sh
python -B tex/consistency.py
cd tex
tectonic --untrusted --outdir .. spectrum-en.tex
tectonic --untrusted --outdir .. spectrum-zh.tex
cd ..
python -B tex/recount.py
```

已附三幅矢量图。如需重画，用 ReportLab 4.4.10 运行 `python -B tex/figure.py`。中文优先使用宋体和黑体，另设 Fandol 后备字体。

The two language wrappers share the same equations and figures. Tested with Tectonic 0.17.0. The final check uses pypdf 6.21.4 and fontTools 4.61.1 to read back and rescore 19 ballots in each PDF.

</details>
