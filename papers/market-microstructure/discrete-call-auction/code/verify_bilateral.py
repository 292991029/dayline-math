"""双边单位独立小簿穷举及去重计数复算。仅标准库。"""
from collections import Counter, defaultdict
from itertools import combinations_with_replacement as choose, product
from math import gcd
from pathlib import Path
from random import Random
from time import perf_counter
import sys

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
from bilateral import Snapshot, support
from lattice import Grid, Rank


def match(b, a, ticks, order=None):
    """逐股配对再独立检查每个合法价格。旧单同价优先。"""
    buyers, sellers = [(p, 0) for p in b], [(p, 0) for p in a]
    if order:
        side, k, q = order
        (buyers if side == "buy" else sellers).extend([(k, 1)]*q)
    buyers.sort(key=lambda t: (-t[0], t[1]))
    sellers.sort()
    fill = matched = 0
    for (x, f), (y, h) in zip(buyers, sellers):
        if x < y:
            break
        matched += 1
        fill += f+h
    assert matched > 0
    prices = {p for p, _ in buyers+sellers}
    pool = {}
    for p in ticks:
        buy = sum(x >= p for x, _ in buyers)
        sell = sum(y <= p for y, _ in sellers)
        if min(buy, sell) != matched:
            continue
        if sum(x > p for x, _ in buyers) > matched or sum(y < p for y, _ in sellers) > matched:
            continue
        pool[p] = abs(buy-sell)
    return fill, pool, prices


def price(result, d, mode, tie):
    _, pool, prices = result
    allowed = pool if mode == "dense" else pool.keys() & prices
    return min(allowed, key=lambda p: (pool[p], abs(p-d), p if tie == "low" else -p))


def check_one(s, order, mode, tie, truth, counts):
    side, k, q = order
    got = support(s, k, q, side=side, mode=mode, tie=tie)
    counts["checks"] += 1
    pairs = got.pairs()
    assert pairs == truth, (s, order, mode, tie, pairs, truth)
    target = sorted({f for f, _ in truth})
    assert got.pair_count == len(truth) and got.count() == len(target)
    assert got.bounds == ((target[0], target[-1]) if target else None)
    if not truth:
        counts["infeasible"] += 1
        return
    if len(got.grids) > 1:
        counts["multi"] += 1
    counts["gcd_holes"] += len(target) < 1+(target[-1]-target[0])//gcd(s.u, s.v)
    counts["multiple_prices"] += len(truth) > len(target)
    assert all(got.has(f, p) for f, p in truth)
    assert all(got.select(i+1) == f for i, f in enumerate(target))
    for t in {-1, 0, 1, q//2, q-1, q, q+1}:
        assert got.count(t) == sum(f <= t for f in target)
    for positive in (False, True):
        costs = [f*(1000+p) for f, p in truth if f or not positive]
        assert got.gross_ticks(1000, filled_only=positive) == (
            (min(costs), max(costs)) if costs else None)


def bucket(value, width):
    lo = value//width*width
    return lo, lo+width-1


def check_books(config, counts, wide):
    J, H, u, v, N, M, z, a = config
    ticks = range(-J, H+1)
    Q, R = min(u*N, v*M), v*M-u*N
    orders = [("buy", k, u*w) for k in range(1+H) for w in (1, N+2)]
    orders.extend(("sell", -k, v*w) for k in range(1+J) for w in (1, M+2))
    prev = ticks if wide else sorted({-J, 0, H})
    rules = list(product(prev, ("dense", "quoted"), ("low", "high")))
    # 完整枚举所有与 D0 和 S0 一致的旧簿，再按精确矩或粗矩归组。
    expected = defaultdict(lambda: [set() for _ in orders])
    for bi, bj, ai, aj in product(
            choose(range(-J, 0), z), choose(range(H+1), N),
            choose(range(-J, 1), M), choose(range(1, H+1), a)):
        counts["books"] += 1
        b, s = (bi+bj)*u, (ai+aj)*v
        old = match(b, s, ticks)
        moments = [(bucket(sum(bi+bj), width), bucket(sum(ai+aj), width)) for width in (1, 4)]
        active = []
        for r in rules:
            groups = [expected[uv+r] for uv in moments]
            if price(old, *r) == 0:
                active.append((r, groups))
        if not active:
            continue
        for j, order in enumerate(orders):
            new = match(b, s, ticks, order)
            counts["trials"] += 1
            for r, groups in active:
                pair = new[0], price(new, *r)
                for group in groups:
                    group[j].add(pair)
    for (U, V, d, mode, tie), answers in expected.items():
        s = Snapshot(J, H, u, v, Q, R, u*(N+z), v*(M+a), U, V, d)
        for order, truth in zip(orders, answers):
            check_one(s, order, mode, tie, truth, counts)
    # 仅对粗窗口抽一部分并集查询。旧簿和新簿不可切换模型。
    for (U, V, d, mode, tie) in expected:
        if mode == "dense" and tie == "low" and d == 0 and U[0] != U[1]:
            s = Snapshot(J, H, u, v, Q, R, u*(N+z), v*(M+a), U, V, d)
            for i, order in enumerate(orders):
                united = set().union(*(expected[U, V, d, m, t][i] for m, t in
                                       product(("dense", "quoted"), ("low", "high"))))
                check_one(s, order, "union", "either", united, counts)
                counts["union"] += 1


def random_grids(n):
    rng = Random(9123)
    for _ in range(n):
        u, v = rng.randint(1, 23), rng.randint(1, 35)
        off = rng.randint(-20, 20)
        def interval():
            return sorted((rng.randint(-5, 10), rng.randint(-5, 10)))
        rows = [Grid(off, u, v, *interval(), *interval()) for _ in range(rng.randint(1, 8))]
        values = set()
        for b in rows:
            s = {off+u*i+v*j for i in range(b.il, b.ih+1) for j in range(b.jl, b.jh+1)}
            assert b.cardinality() == len(s)
            values |= s
        index = Rank(rows)
        assert index.total == len(values)
        for t in [rng.randrange(min(values)-1, max(values)+3) for _ in range(3)]:
            assert index.count(t) == sum(k <= t for k in values)
            assert (t in values) == any(b.includes(t) for b in rows)
        if _ % 8 == 0:
            j = rng.randint(1, len(values))
            assert index.select(j) == sorted(values)[j-1]
    print("random rectangle unions", n)


def check_holes():
    cases = 0
    for u, v in product(range(1, 13), repeat=2):
        g = gcd(u, v)
        a, b = u//g, v//g
        # 不用模逆。直接把两种硬币重复加入，生成所需范围的全部可表数。
        semigroup = {0}
        for k in range(1, 13*(a+b)+1):
            if k-a in semigroup or k-b in semigroup:
                semigroup.add(k)
        for m, n in product(range(1, 15), repeat=2):
            x = Grid(0, u, v, 0, m-1, 0, n-1)
            reached = {a*i+b*j for i in range(m) for j in range(n)}
            length = max(reached)
            missing = set(range(length+1))-reached
            inner = {t for t in missing if t in semigroup and length-t in semigroup}
            assert x.holes() == (len(missing), len(inner)), (x, missing, inner)
            cases += 1
    print("grid hole theorem", cases)


def examples():
    # 分支间错误独立化会虚报 7。全部候选 4*11 本中，仅 9 本支持报价模型的旧价。
    s = Snapshot(3, 3, 3, 2, 6, 2, 9, 10, (-1, -1), (-6, -6), -1)
    ticks = range(-3, 4)
    buys = [b*3 for b in choose(ticks, 3) if sum(b) == -1 and sum(p >= 0 for p in b) == 2]
    asks = [a*2 for a in choose(ticks, 5) if sum(a) == -6 and sum(p <= 0 for p in a) == 4]
    assert (len(buys), len(asks)) == (4, 11)
    for mode, tie in product(("dense", "quoted"), ("low", "high")):
        hist = Counter()
        for b, c in product(buys, asks):
            if price(match(b, c, ticks), -1, mode, tie) != 0:
                continue
            trial = match(b, c, ticks, ("buy", 2, 12))
            hist[trial[0], price(trial, -1, mode, tie)] += 1
        out = support(s, 2, 12, mode=mode, tie=tie)
        assert out.pairs() == set(hist)
        if mode == "quoted":
            assert hist == {(5, 2): 1, (8, 2): 3, (10, 2): 5}
            assert sum(grid.cardinality() for grid in out.grids) == 4 and out.count() == 3
        else:
            assert out.pairs() == {(8, 2), (10, 2)}
    for scale in (1, 2, 100):
        s = Snapshot(1, 2, 2*scale, 3*scale, 4*scale, 2*scale, 4*scale, 9*scale,
                     (2, 2), (1, 1))
        for m in ("dense", "quoted", "union"):
            a = support(s, 1, 8*scale, mode=m)
            assert a.pairs() == {(k*scale, 1) for k in (2, 4, 5, 7)}
            assert support(s, 1, 4*scale, mode=m).pairs() == {(2*scale, 1), (4*scale, 0), (4*scale, 1)}
    # 互素且两侧计数都能变。10 与 13 即使做过两端的无限硬币检查仍不可达。
    s = Snapshot(1, 2, 3, 4, 30, 2, 30, 36, (10, 10), (1, 1))
    a = support(s, 1, 24)
    assert a.grids == {Grid(2, 3, 4, 0, 5, 0, 1)}
    assert next(iter(a.grids)).holes() == (8, 2)
    assert a.pairs() == {(t, 1) for t in (2, 5, 6, 8, 9, 11, 12, 14, 15, 17, 18, 21)}
    # 直接枚举与精确矩相符的簿，按股形成价格队列进行重撮合。
    buys = [b*3 for b in choose(range(3), 10) if sum(b) == 10]
    asks = [(c+(p,))*4 for c in choose((-1, 0), 8) for p in (1, 2) if sum(c)+p == 1]
    assert len(buys) == 6 and len(asks) == 2
    for mode, tie in product(("dense", "quoted"), ("low", "high")):
        wanted = set()
        for b, c in product(buys, asks):
            assert price(match(b, c, range(-1, 3)), 0, mode, tie) == 0
            new = match(b, c, range(-1, 3), ("buy", 1, 24))
            wanted.add((new[0], price(new, 0, mode, tie)))
        assert wanted == support(s, 1, 24, mode=mode, tie=tie).pairs() == a.pairs()
    # 大数量级下仍可核实精确个数。宽度为 A,B 的两个计数闭区间都从 0 起。
    weight = 10**18
    s = Snapshot(1, 2, 2, 3, 4*weight, 2*weight, 4*weight, 9*weight,
                 (2*weight, 2*weight), (weight, 2*weight))
    a = support(s, 1, 8*weight)
    assert a.bounds == (2*weight, 7*weight)
    assert a.count() == 5*weight-1 and a.select(2) == 2*weight+2
    assert a.select(a.count()-1) == 7*weight-2
    print("large book", a.bounds, a.count(), a.pair_count)
    # 非法汇总或非整单位申报。
    assert support(Snapshot(1, 2, 2, 3, 4, 1, 4, 9, (2, 2), (1, 1)), 1, 8).bounds is None
    for side, k in (("buy", 1), ("sell", -1)):
        try:
            support(s, k, 1, side=side)
        except ValueError:
            continue
        raise AssertionError("未拒绝不合法单位")


BASE = (
    (1, 2, 2, 3, 2, 2, 0, 1), (2, 1, 3, 2, 2, 2, 1, 0),
    (1, 1, 2, 2, 2, 2, 1, 1), (0, 3, 4, 6, 3, 2, 0, 1),
    (3, 0, 6, 4, 2, 3, 1, 0), (1, 2, 3, 2, 2, 2, 1, 1),
    (2, 1, 2, 3, 2, 2, 1, 1), (1, 3, 3, 6, 2, 1, 1, 2),
    (1, 1, 1, 3, 3, 1, 1, 1), (1, 1, 3, 1, 1, 3, 1, 1),
)
MORE = (
    (2, 2, 2, 3, 3, 2, 1, 2), (2, 2, 6, 4, 2, 3, 2, 1),
    (1, 4, 3, 5, 2, 2, 0, 2), (4, 1, 5, 3, 2, 2, 2, 0),
    (3, 2, 2, 2, 3, 2, 1, 2), (2, 3, 4, 2, 1, 3, 2, 1),
)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("请勿使用 -O")
    start = perf_counter()
    more = "--more" in sys.argv
    examples()
    check_holes()
    counts = Counter()
    for case in BASE+(MORE if more else ()):
        check_books(case, counts, more)
    print("books", dict(counts), flush=True)
    random_grids(3500 if more else 350)
    print(f"elapsed {perf_counter()-start:.3f} s")
