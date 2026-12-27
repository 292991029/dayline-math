"""机队存量、信源依赖与日期偏移。只读取同目录两张数据表，Python 3.10+。"""

from collections import defaultdict
from csv import DictReader
from datetime import date
from functools import lru_cache
from itertools import product
from pathlib import Path
from random import Random
from sys import argv
from time import perf_counter


def read_table(name):
    with Path(__file__).with_name(name).open(encoding="utf-8-sig", newline="") as f:
        rows = list(DictReader(f))
    assert rows and all(None not in r and all(v is not None for v in r.values()) for r in rows)
    return rows


def subset(a, b):
    return a & b == a


def minimal(masks):
    result = []
    for mask in sorted(set(masks), key=lambda x: (x.bit_count(), x)):
        if not any(subset(m, mask) for m in result):
            result.append(mask)
    return tuple(result)


@lru_cache(None)
def hits(witnesses):
    """所有包含极小击中集。一个见证是需要同时存在的根源位掩码。"""
    choices = (0,)
    for w in sorted(set(witnesses), key=int.bit_count):
        choices = minimal(h if h & w else h | (1 << i)
                          for h in choices for i in range(w.bit_length()) if w >> i & 1)
    return choices


def keep(front, f, left, right):
    """同一资源状态、同一目标值，保留对任何相同后缀都可能必要的标签。"""
    if any(subset(g, f) and a <= left and b >= right for g, a, b in front):
        return
    front[:] = [(g, a, b) for g, a, b in front
                if not (subset(f, g) and left <= a and right >= b)]
    front.append((f, left, right))


def variants(q, resources, start, end, anchor, bounds, date_support, false_support, *,
             neutral_bounds):
    """切片内合同、入列、日期断言的真值固定。日期锚点可以随其见证一并撤掉。"""
    low, high = bounds
    if not neutral_bounds[0] <= low <= high <= neutral_bounds[1]:
        raise ValueError("全局偏移区间须包含所有有效锚点的局部区间")
    left, right = max(low, start-anchor), min(high, end-anchor)
    if left <= right:
        for f in hits(false_support):
            yield q, resources, f, left, right
    for f in hits(false_support + date_support):
        # 日期来源失效后该批不参与极差，虚拟偏移可取全局域中的任意值。
        yield q, resources, f, *neutral_bounds


def profiles(batches, bounds, limits):
    """每个数量的全部不被支配的（所需撤源集合，最小批间偏移极差）。"""
    assert bounds[0] <= bounds[1]
    states = {(0, (0,) * len(limits)): [(0, *bounds)]}
    for options in batches:
        nxt = defaultdict(list)
        for dq, dz, g, a, b in options:
            assert len(dz) == len(limits) and min(dz, default=0) >= 0
            for (q, z), front in states.items():
                new = tuple(x+y for x, y in zip(z, dz))
                if any(value > cap for value, (_, cap) in zip(new, limits)):
                    continue
                for f, left, right in front:
                    keep(nxt[q+dq, new], f | g, max(a, left), min(b, right))
        states = nxt
    final = defaultdict(list)
    for (q, z), front in states.items():
        if all(value >= floor for value, (floor, _) in zip(z, limits)):
            for f, a, b in front:
                keep(final[q], f, max(0, a-b), 0)
    return {q: sorted((f, r) for f, r, _ in front) for q, front in final.items()}


def allowed(profile, removed, rho):
    return {q for q, terms in profile.items()
            if any(subset(f, removed) and r <= rho for f, r in terms)}


def cuts(profile, target, rho):
    return minimal(f for q, terms in profile.items() if target(q) for f, r in terms if r <= rho)


def names(masks, roots):
    return ["+".join(k for i, k in enumerate(roots) if mask >> i & 1) or "none"
            for mask in masks]


# 一、真实四船。G=1，B=2，H=4 仅用于共同上游假设。
def day(s):
    return date.fromisoformat(s).toordinal()


START, END = day("2024-01-01"), day("2024-03-31")
APR, MAY = "2024-04-01", "2024-05-14"


# 二、真实月报。只处理能由零退出路径解释的序列。
def stock_windows(rows):
    spans = []
    for i, r in enumerate(rows):
        n = int(r["C919总数"])
        a = int(r["C919引进"]) if i else 0
        assert r["期号"] == f"M{i}"
        assert n == sum(int(r["C919"+name]) for name in ("自有", "融资租赁", "经营租赁"))
        assert r["落款日"] <= r["采用披露日"] and r["原件"].startswith("https://")
        if i:
            assert (n-a == spans[-1][1] and r["C919退出"] in ("", "0"))
            exits = int(rows[i-1]["机队总数"])+int(r["引进全机型"])-int(r["机队总数"])
            assert exits >= 0 and (str(exits) == r["退出全机型"] or
                                   (i == 8 and not r["退出全机型"] and exits == 0))
        if i == 13:
            assert (a, r["C919退出"]) == (0, "0")
        spans.append((n-a, n))
    return spans


def linear_cut(spans, k):
    """每份报告一个失效单位，单次扫描求使毛引进小于 k 的最小撤除数。"""
    assert k >= 1 and all(0 <= a <= b for a, b in spans)
    assert spans[0][0] == spans[0][1]
    assert all(b == c for (_, b), (c, _) in zip(spans, spans[1:]))
    left = best = 0
    for j, (_, end) in enumerate(spans):
        while left <= j and end-spans[left][0] >= k:
            left += 1
        best = max(best, j-left+1)
    return len(spans)-best


def stock_cuts(spans, k, witnesses):
    """窗口外的整份报告均须失效，可处理共同源、同源转载及替代证明。"""
    assert len(spans) == len(witnesses) and k >= 1
    candidates = set()
    for x in {a for a, _ in spans} | {0}:
        must_hit = tuple(w for (a, b), support in zip(spans, witnesses)
                         if a < x or b >= x+k for w in support)
        candidates.update(hits(must_hit))
    return minimal(candidates)


def stock_oracle(rows):
    """不使用区间推论。按月在存量格点上分别选择保留或丢弃，逐个掩码求毛引进下界。"""
    top = max(int(row["C919总数"]) for row in rows)
    levels = range(top+1)
    inf = float("inf")
    answers = {}

    def visit(i, cost, mask):
        if i == len(rows):
            answers[mask] = min(cost)
            return
        row = rows[i]
        n, a = int(row["C919总数"]), int(row["C919引进"])
        r = int(row["C919退出"]) if row["C919退出"] else None
        # 已报入量和终值固定。未明示退出时逐一尝试所有可行期初存量。
        v = [inf] * (top+1)
        v[n] = min((cost[prev]+a for prev in levels
                    if 0 <= prev+a-n <= prev and r in (None, prev+a-n)), default=inf)
        visit(i+1, v, mask)
        # 丢失该期，前后库存 p -> q 的最小毛引进为 max(q-p,0)。
        # 末期若未报告，保持前一期存量就能达到同样的最小值，无须特判月份。
        nxt = [min(cost[p]+max(0, q-p) for p in levels) for q in levels]
        visit(i+1, nxt, mask | (1 << i))

    fixed = [inf] * (top+1)
    fixed[int(rows[0]["C919总数"])] = 0
    visit(1, fixed, 0)
    visit(1, [0]*(top+1), 1)
    return answers


def retention_costs(rows):
    """有退出时，分别求恰保留 k 份报告的最低年度毛引进。两棵树维护前缀和后缀最小值。"""
    n = [int(row["C919总数"]) for row in rows]
    a = [int(row["C919引进"]) if i else 0 for i, row in enumerate(rows)]
    u = [n[0]]
    for i in range(1, len(rows)):
        r = rows[i]["C919退出"]
        # 未明示退出时，只用期初量下界，不把实际退出固定成零。
        required = n[i]-a[i]+int(r) if r else n[i]-a[i]
        assert n[i] >= a[i] >= 0 and (n[i-1] == required if r else n[i-1] >= required)
        u.append(required)
    rank = {v: i+1 for i, v in enumerate(sorted(set(n+u)))}
    size = len(rank)
    inf = float("inf")

    def lookup(tree, i):
        val = inf
        while i > 0:
            val = min(val, tree[i])
            i -= i & -i
        return val

    def insert(tree, i, val):
        while i <= size:
            tree[i] = min(tree[i], val)
            i += i & -i

    prev = a
    table = [0, min(a)]
    for _ in range(2, len(rows)+1):
        left, right = [inf]*(size+1), [inf]*(size+1)
        nxt = []
        for j, required in enumerate(u):
            x = rank[required]
            cost = min(lookup(left, x)+required, lookup(right, size+1-x))
            nxt.append(a[j]+cost)
            # 查询后插入，保证前驱严格早于 j。
            insert(left, rank[n[j]], prev[j]-n[j])
            insert(right, size+1-rank[n[j]], prev[j])
        prev = nxt
        table.append(min(prev))
    return table


def check_costs(rows, oracle):
    m = len(rows)
    truth = [float("inf")] * (m+1)
    for mask, q in oracle.items():
        k = m-mask.bit_count()
        truth[k] = min(truth[k], q)
    assert retention_costs(rows) == truth


def check_exits():
    # 第 13 期也可以是中间月。若当期遗失，第 14 期存量仍迫使此前至少引进 1 架。
    extended = [{"C919总数": str(int(i >= 13)), "C919引进": str(int(i == 13)),
                 "C919退出": "0"} for i in range(15)]
    by_mask = stock_oracle(extended)
    assert by_mask[1 << 13] == 1
    check_costs(extended, by_mask)
    rng = Random(123)
    sets = 0
    for _ in range(120):
        stock = rng.randint(0, 4)
        seq = [{"C919总数": str(stock), "C919引进": "0", "C919退出": "0"}]
        for _ in range(rng.randint(1, 6)):
            a = rng.randint(0, 3)
            r = rng.randint(0, stock)
            stock += a-r
            seq.append({"C919总数": str(stock), "C919引进": str(a),
                        "C919退出": str(r) if rng.getrandbits(1) else ""})
        truth = stock_oracle(seq)
        check_costs(seq, truth)
        sets += len(truth)
    print("Exit cases", 120, "masks", sets)


def check_fleet():
    rows = read_table("东航逐月.csv")
    assert len(rows) == 14
    rng = Random(818)
    checks = 0
    current = rows[1:13]
    assert sum(int(r["引进全机型"]) for r in current) == 48
    exits = [int(rows[i-1]["机队总数"])+int(rows[i]["引进全机型"])-int(rows[i]["机队总数"])
             for i in range(1, 13)]
    assert sum(exits) == 26 and exits[7] == 0
    assert [(r["月份"], int(r["C919引进"])) for r in current if int(r["C919引进"])] == [
        ("2025-06", 1), ("2025-11", 2), ("2025-12", 1)]
    for cut in ("2026-01-16", "2026-02-14"):
        sample = [r for r in rows if r["采用披露日"] <= cut]
        spans = stock_windows(sample)
        n = len(spans)
        oracle = stock_oracle(sample)
        check_costs(sample, oracle)
        assert len(oracle) == 1 << n
        for mask, value in oracle.items():
            kept = [s for i, s in enumerate(spans) if not mask >> i & 1]
            assert value == (kept[-1][1] - kept[0][0] if kept else 0)
        support = [(1 << i,) for i in range(n)]
        for k in range(1, 6):
            answer = stock_cuts(spans, k, support)
            expected = minimal(mask for mask, x in oracle.items() if x < k)
            assert answer == expected and linear_cut(spans, k) == min(f.bit_count() for f in expected)
        cuts4 = stock_cuts(spans, 4, support)
        assert set(cuts4) == {127, sum(1 << j for j in range(12, n))}
        shared = [(m | (1 << n),) for (m,) in support]
        assert set(stock_cuts(spans, 4, shared)) == set(cuts4) | {1 << n}
        # 将四个假想信源按不同与、或组合映射到每期。对照逐项删除和状态枚举。
        for _ in range(50):
            families = [rng.choice([(1,), (3,), (2, 4), (3, 5), (5, 10), (8,), (0,)])
                        for _ in sample]
            for k in (1, 2, 3, 4):
                predicted = stock_cuts(spans, k, families)
                for f in range(16):
                    removed = sum(1 << i for i, group in enumerate(families)
                                  if all(w & f for w in group))
                    assert any(subset(g, f) for g in predicted) == (oracle[removed] < k)
                    checks += 1
        # 删除任一年度内报告后，同期多引一架、多退一架，仍能复现所有其他期末存量。
        for missing in range(1, 13):
            stock, gross = int(sample[0]["C919总数"]), 0
            for i, row in enumerate(sample[1:], 1):
                a = int(row["C919引进"])+int(missing == i)
                r = int(missing == i)
                assert r <= stock
                stock += a-r
                assert stock == int(row["C919总数"])
                if i <= 12:
                    gross += a
            assert gross == 5
        print("C919", cut, len(oracle), "masks", names(cuts4, [r["期号"] for r in sample]))
    # 非零退出反例。先入1再退1又入1，首尾跨度只有1，实际累计2。
    flow = [(0, 0), (1, 0), (0, 1), (1, 0)]
    negative = [{"C919总数": str(n), "C919引进": str(a), "C919退出": str(r)}
                for (a, r), n in zip(flow, (0, 1, 0, 1))]
    assert stock_oracle(negative)[0] == 2
    assert retention_costs(negative)[-1] == 2
    print("Upstream scenarios", checks)


# 三、合成识别实验。两个日期 0、1 同时代表两个统计期。入列日不得早于接收日。
# 每批为（不可拆重量，报道日，日期支持，证明属甲的支持）。
def joint_front(batches, bounds, cap_a, entrants, waiting, local_bounds=None):
    total = sum(row[0] for row in batches)
    limits = [(cap_a, cap_a), (entrants, entrants), waiting]
    groups = []
    for i, (weight, anchor, source, a_support) in enumerate(batches):
        active = bounds if local_bounds is None else local_bounds[i]
        opts = []
        for belongs, (y, entry) in product((0, 1), ((0, 0), (0, 1), (1, 1))):
            z = (weight*belongs, weight*int(entry == 0), weight*int(y < entry))
            q = weight*int(belongs and y == 0)
            conflicts = () if belongs else a_support
            opts.extend(variants(q, z, y, y, anchor, active, source, conflicts,
                                 neutral_bounds=bounds))
        groups.append(opts)
    assert 0 <= cap_a <= total
    return profiles(groups, bounds, limits)


def brute_joint(batches, bounds, cap_a, entrants, waiting, local_bounds=None):
    """独立枚举合同、接收日、入列日、失效源。直接对有效的报道日期算实际偏移。"""
    out = [dict() for _ in range(16)]
    for choice in product(tuple(product((0, 1), repeat=3)), repeat=len(batches)):
        if any(e < y for _, y, e in choice):
            continue
        chosen = list(zip(batches, choice))
        if sum(w for (w, *_), (c, _, _) in chosen if c) != cap_a:
            continue
        if sum(w for (w, *_), (_, _, e) in chosen if e == 0) != entrants:
            continue
        pending = sum(w for (w, *_), (_, y, e) in chosen if y == 0 and e == 1)
        if not waiting[0] <= pending <= waiting[1]:
            continue
        q = sum(w for (w, *_), (c, y, _) in chosen if c and y == 0)
        for gone in range(16):
            deltas = []
            for i, ((_, g, dates, contracts), (c, y, _)) in enumerate(chosen):
                if not c and any(not (w & gone) for w in contracts):
                    break
                if any(not (w & gone) for w in dates):
                    lo, hi = bounds if local_bounds is None else local_bounds[i]
                    if not lo <= y-g <= hi:
                        break
                    deltas.append(y-g)
            else:
                span = max(deltas)-min(deltas) if deltas else 0
                out[gone][q] = min(span, out[gone].get(q, span))
    return out


def check_joint():
    # 位掩码依次为 X、Y、Z、R。
    main = [(2, 0, (2,), ()), (3, 1, (4,), ()), (5, 0, (8,), (1,))]
    p = joint_front(main, (-1, 1), 5, 5, (1, 3))
    assert set(p) == {2, 3, 5} and allowed(p, 0, 2) == {5}
    assert p[3] == [(1, 2), (3, 1), (5, 1), (7, 0), (11, 0), (13, 0)]
    assert p[2] == [(1, 0)] and p[5] == [(0, 0)]
    for rho in range(3):
        print("Synthetic Q=3", rho, names(cuts(p, lambda q: q == 3, rho), "XYZR"))
    unconstrained = set().union(*(set(joint_front(main, (-1, 1), x, 5, (1, 3)))
                                  for x in range(11)))
    assert unconstrained == {0, 2, 3, 5, 7, 8}
    # 反例。两个前缀极差相同，接上同一后缀后极差不同。不能按极差或撤源数提前合并。
    assert max(0, 2-0) > max(0, 2-2)
    assert hits((1 | 2, 1 | 4)) == (1, 6)
    assert hits((1 | 2, 1 | 4, 2, 4)) == (6,)
    assert hits((0,)) == ()
    rng = Random(20261226)
    families = [(), (1,), (2,), (4,), (8,), (1, 2), (3, 5), (5, 10), (7, 12), (0,)]
    trials = [(main, (-1, 1), 5, 5, (1, 3))]
    for _ in range(300):
        batch = [(rng.randint(1, 5), rng.randint(-1, 2), rng.choice(families),
                  rng.choice(families)) for _ in range(rng.randint(1, 3))]
        weights = [w for w, *_ in batch]
        cap = sum(w*rng.randint(0, 1) for w in weights)
        entry = sum(w*rng.randint(0, 1) for w in weights)
        limit = (-rng.randint(0, 2), rng.randint(0, 2))
        trials.append((batch, limit, cap, entry, (rng.randint(0, 1), rng.randint(1, 6))))
    count = impossible = 0
    for args in trials:
        prof = joint_front(*args)
        truth = brute_joint(*args)
        for gone, totals in enumerate(truth):
            for r in range(args[1][1]-args[1][0]+2):
                target = {q for q, minimum in totals.items() if minimum <= r}
                assert allowed(prof, gone, r) == target
                count += 1
                impossible += not target
    print("Joint cases", len(trials), "checks", count, "empty", impossible)

    # 两个有效锚点局部偏移各自固定为0和2。删去任一锚点后，单元素极差为0。
    forced = [list(variants(1, (), d, d, 0, (d, d), (root,), (),
                            neutral_bounds=(0, 2))) for root, d in [(1, 0), (2, 2)]]
    profile = profiles(forced, (0, 2), ())
    assert profile == {2: [(0, 2), (1, 0), (2, 0)]}
    assert not allowed(profile, 0, 1)
    assert all(allowed(profile, f, 0) == {2} for f in (1, 2, 3))
    # 独立枚举器在撤锚后直接忽略该批偏移，不借助全局虚拟偏移。
    rng = Random(4126)
    checks = 0
    for batch, _, cap, entry, wait in trials[:101]:
        local = [tuple(sorted((rng.randint(-2, 2), rng.randint(-2, 2)))) for _ in batch]
        args = batch, (-2, 2), cap, entry, wait, local
        p = joint_front(*args)
        for gone, totals in enumerate(brute_joint(*args)):
            for r in range(5):
                assert allowed(p, gone, r) == {q for q, m in totals.items() if m <= r}
                checks += 1
    print("Heterogeneous date bounds", checks)


def check_signed():
    """有正负偏移的日历小例，直接按日期枚举，独立于窗口剪枝。"""
    rng = Random(4242)
    checks = 0
    for _ in range(250):
        low, high = -rng.randint(0, 3), rng.randint(0, 3)
        batches, daily = [], []
        for _ in range(rng.randint(1, 4)):
            weight = rng.randint(1, 7)
            g = rng.choice((START, END))+rng.randint(-3, 3)
            a, b = g+rng.randint(-3, 2), g+rng.randint(-2, 3)
            daily.append([(y-g, weight if START <= y <= END else 0)
                          for y in range(a, b+1) if low <= y-g <= high])
            options = []
            for u, v, q in ((a, min(b, START-1), 0), (max(START, a), min(END, b), weight),
                            (max(a, END+1), b, 0)):
                if u <= v:
                    options.extend(variants(q, (), u, v, g, (low, high), (0,), (),
                                            neutral_bounds=(low, high)))
            batches.append(options)
        p = profiles(batches, (low, high), ())
        outcomes = set()
        for values in product(*daily):
            d, w = zip(*values)
            outcomes.add((sum(w), max(d)-min(d)))
        for r in range(high-low+2):
            assert allowed(p, 0, r) == {q for q, spread in outcomes if spread <= r}
            checks += 1
    print("Signed daily cases", 250, "checks", checks)


def scale_demo():
    """同一无退出序列上，两种算法求撤除最少份数。单阈值与完整张数表的输出量不同。"""
    for count in (100, 300, 600, 100000):
        spans, rows, stock = [], [], 10
        for i in range(count):
            a = int(i % 3 == 1)
            spans.append((stock, stock+a))
            stock += a
            rows.append({"C919总数": str(stock), "C919引进": str(a), "C919退出": "0"})
        k = count//6
        t = perf_counter()
        result = linear_cut(spans, k)
        elapsed = perf_counter()-t
        print("linear", count, "cut", result, "ms", round(1000*elapsed, 3))
        if count <= 600:
            t = perf_counter()
            table = retention_costs(rows)
            elapsed = perf_counter()-t
            assert count-max(j for j, q in enumerate(table) if q < k) == result
            print("all counts", count, "ms", round(1000*elapsed, 3))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O so the checks remain enabled.")
    before = perf_counter()
    check_fleet()
    check_exits()
    check_joint()
    check_signed()
    print("Verified in %.3f s" % (perf_counter()-before))
    if "--scale" in argv:
        scale_demo()
