# 复算说明 · Replication notes

`check.py` 先比较两份源码的全部行内数学、独立公式块，以及标签、引用、参考文献键与链接。再以隔离模式逐项运行下表程序。Python 只使用标准库，默认不读历史行情，不联网、不访问账户。请保留 `code/` 下的相对路径。

The runner compares all inline expressions and display blocks, cross-references and bibliography links in source order. It then executes the six suites below as isolated Python processes. Keep the code directory intact. The tests use only synthetic inputs and the Python standard library.

| 程序 / Suite | 对应检验 / Scope | 预期结果 / Expected |
|---|---|---|
| `opening.py` | 表 1、未匹配量与单档价带 / Table 1, signed residual and single-tick band | 278 books per price model, 352 family checks |
| `same_limit.py` | 第 5 节，替代性试单 / Section 5, alternative orders | 1,015 queue pairs, 62,316 comparisons, 2,633 repricings with equal fills |
| `snapshots.py` | 归一化字段与时点 / Normalized synthetic records | 7 synthetic cases, no historical feed |
| `by_rank.py` | 排序位置独立验证 / Rank-based reference | 503 snapshots, 284,878 candidate books, 17,478 comparisons |
| `verify.py --more` | 基本模型 / Basic model | 41,408 books, 457,280 comparisons, 14,438 groups with gaps |
| `verify_bilateral.py --more` | 双边申报单位 / Two-sided lots | 3,289 books, 183,344 comparisons, 28,224 gap checks, 3,500 random unions |

运行单项时可在材料根目录执行以下命令。For an individual suite run, for example,

```powershell
python -I -B -S -X utf8 code/opening.py
python -I -B -S -X utf8 code/verify_bilateral.py --more
```

`support.py` 实现基本模型，`bilateral.py` 及 `lattice.py` 实现双边推广。各项计数对应代码中的固定网格及随机种子，文中的数值在 Python 3.13.8 复算。不同 Python 版本的随机抽样细节可能改变个别统计。测试断言依赖未优化的解释器。复算通过不构成一般性证明。基本模型中额外生成的 480 个已知见证只能检查漏报。

The basic solver is in `support.py`, and the extension in `bilateral.py` and `lattice.py`. Counts refer to the fixed grids and seeds in the scripts, tested with Python 3.13.8. Minor differences in random generation across versions may change sample counts. Use an interpreter with assertions enabled. Synthetic tests check implementations and do not replace the proofs. The additional 480 known witnesses in the basic suite test coverage only.

## 快照字段与范围 · Snapshot schema

`python -I -B -S -X utf8 code/snapshots.py --template` 仅打印示例表头和一条合成行。可选的 CSV 入口接受按该表头排序的 UTF-8 归一化普通深市主板样本。核验者须另行确认授权、同一事件状态、有效竞价范围、竞价阶段和均价舍入口径。默认复算不需要该输入。

The optional CSV diagnostic accepts normalized UTF-8 opening records in the exact template order. The operator must independently establish data rights, event identity, eligible price range, auction phase and rounding. The supplied checks never require an external CSV.

| 字段 / Fields | 单位和含义 / Units and meaning |
|---|---|
| `case, symbol` | 样本、证券标识 / Record and security identifiers |
| `quote_time, x3_time, x4_time` | 上海本地 ISO 时间字符串一致，09:15 至 09:25 前 / Identical local ISO timestamps, excluding 09:25 |
| `low_cent, high_cent, prev_cent, p_cent` | 合法上下界、前收、虚拟价，整数分 / Band, close, indicative price in cents |
| `matched, sell_minus_buy` | 正匹配量及原价卖余减买余，股 / Positive match and unmatched asks minus unmatched bids at the indicative price |
| `buy_qty, sell_qty` | 有效委托簿买卖总股数 / Total eligible bid and ask shares |
| `buy_avg, sell_avg, buy_error, sell_error` | 两均价及闭区间半宽，十进制元 / Means and closed-interval half-widths in CNY |
| `limit_cent, order_qty` | 假设买入限价（分）、整手股数 / Hypothetical bid limit in cents, shares in lots of 100 |

`sell_minus_buy` 只计虚拟价上的未匹配量。比如原价卖余 99 股，在低一档增加 300 股旧买、高三档增加 50 股旧卖后，该字段仍为 99，两侧总量之差却从 99 变为 −151。`Q=0` 不在模型定义域内。

The signed residual excludes orders away from the indicative price. With 99 unmatched asks, adding 300 bids below that price and 50 asks above it leaves the residual at 99 even when total asks minus total bids changes from 99 to −151. The model excludes zero initial matches.

`invalid` 指输入不满足接口约束，`incompatible` 指给定模型无法解释完整快照。二者均不能解释为零获配。程序不推定同一时间字符串必然对应同一状态。所有结果限于论文的静态模型。

An invalid row fails input validation. An incompatible row has no witness in the stated models. Neither means a zero fill. Equal timestamp strings alone cannot establish event identity.
