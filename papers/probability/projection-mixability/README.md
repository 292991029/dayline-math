# 投影完全可混合性与同时方差限额

**Complete mixability under projection and simultaneous variance bounds**

| 版本 | 论文 | 补充材料 | 编译入口 |
| --- | --- | --- | --- |
| 中文 | [正文](main-zh.pdf) | [补充材料](supplement-zh.pdf) | [main-zh.tex](main-zh.tex) · [supplement-zh.tex](supplement-zh.tex) |
| English | [Article](main-en.pdf) | [Supplement](supplement-en.pdf) | [main-en.tex](main-en.tex) · [supplement-en.tex](supplement-en.tex) |

## 研究问题

同一个随机和，任意两个方向都能通过选择相依关系消除波动。三个方向一起检验时，还能用同一种相依关系做到吗？第 6 节给出三维有界例子。三项坐标方差的最大值至少为 1/60，且下界可达。若把总和改为三个向量的平均，相应数值为 1/540。

第 1 节陈述精确检验规模和投影阈值。第 3 节给出反例，其中严格星形单峰的结论限于三维、三个加数，未解决上水平集凸或密度对数凹的情形。第 4 节给出固定清单的最坏相对损失，并处理指定协方差与矩匹配。第 5 节固定边缘分布，说明二阶展开为何需要逆矩条件。补充材料分别处理阈值附近的变化率、径向极值和有限分组。

## Reproduction and scope

All examples are synthetic. The article and supplement share the mathematical source and numbering across languages. Sections 3 and 4 distinguish failure of joint feasibility from the worst relative loss. The strict covariance condition is sufficient. The ratio alone gives no positive lower bound on the absolute variance at a fixed covariance. Section 5 treats a fixed distribution and states the hypothesis for the quadratic expansion.

[Reproduction instructions and limits of the checks](REPRODUCE.md) cover the exact certificates, the optional numerical experiments and the four PDF builds. Python 3.10 or newer suffices for the exact checks.

```text
python -X utf8 -B checks/integrity.py
python -X utf8 -B reproduce.py --quick
```
