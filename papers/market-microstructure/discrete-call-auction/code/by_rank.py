"""按成交边界的四个序统计量独立重算，不使用竞价主稿的累计差分支。"""
from bisect import bisect_left, bisect_right
from collections import Counter
from itertools import product
from pathlib import Path
from random import Random
import sys

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
from support import Snapshot, compatible, support


def side_vectors(s, buy, lot):
    """直接枚举每档整块数。s.V 始终以股乘档计，s.U 以买手乘档计。"""
    t = s.Tb if buy else s.Ta
    active = s.Q + max(-s.R if buy else s.R, 0)
    if active > t or active % lot or t % lot:
        return
    lo, hi = (tuple(x*s.h for x in s.U) if buy else s.V)
    if lo > hi:
        return
    pivot = 0 if buy else 1
    lower = (t-active if buy else active)//lot
    upper = t//lot-lower

    def search(p, left, right, cost, prefix):
        if p > s.H:
            if left == right == 0 and lo <= cost <= hi:
                yield prefix
            return
        if p >= pivot and left:
            return
        if p < pivot:
            mn, mx = p*left+pivot*right, (pivot-1)*left+s.H*right
        else:
            mn, mx = p*right, s.H*right
        if cost+lot*mn > hi or cost+lot*mx < lo:
            return
        available = left if p < pivot else right
        first = available if p == pivot-1 or p == s.H else 0
        for count in range(first, available+1):
            q = count*lot
            yield from search(p+1, left-count if p < pivot else left,
                              right-count if p >= pivot else right,
                              cost+p*q, prefix+(p,)*q)
    yield from search(-s.J, lower, upper, 0, ())


def cross(b, a, d, quoted):
    """升序股价队列。第 M 与 M+1 对给出严格优价约束和足额成交的四个端点。"""
    low, high = 0, min(len(b), len(a))
    while low < high:
        m = (low+high+1)//2
        if b[-m] >= a[m-1]:
            low = m
        else:
            high = m-1
    m = low
    assert m > 0
    left, right = a[m-1], b[-m]
    if len(b) > m:
        left = max(left, b[-m-1])
    if len(a) > m:
        right = min(right, a[m])
    assert left <= right
    quoted_prices = set(a) | set(b)
    ranks = {}
    for p in range(left, right+1):
        if not quoted or p in quoted_prices:
            imbalance = len(b)-bisect_left(b, p)-bisect_right(a, p)
            ranks[p] = abs(imbalance), abs(p-d)
    winning = min(ranks.values())
    winners = tuple(p for p, score in ranks.items() if score == winning)
    return m, winners, any(p not in quoted_prices for p in winners)


def replay(b, a, d, quoted, side, limit, q):
    if side == "buy":
        before = len(b)-bisect_left(b, limit)
        b = tuple(sorted(b+(limit,)*q))
    else:
        before = bisect_right(a, limit)
        a = tuple(sorted(a+(limit,)*q))
    m, win, blank = cross(b, a, d, quoted)
    return max(0, min(q, m-before)), win, blank


def exact(s, orders, stats, ask_lot=1):
    bside = list(side_vectors(s, True, s.h))
    aside = list(side_vectors(s, False, ask_lot))
    stats["books"] += len(bside)*len(aside)
    answer = {}
    for mode in ("dense", "quoted"):
        for order in orders:
            for tie in ("low", "high", "either"):
                answer[mode, tie, order] = set()
        for b, a in product(bside, aside):
            m, original, empty = cross(b, a, s.previous, mode == "quoted")
            if 0 not in original:
                continue
            assert m == s.Q
            if len(original) > 1:
                assert mode == "quoted"
                stats["old_ties"] += 1
            if empty:
                stats["old_empty"] += 1
            for order in orders:
                fill, winners, blank = replay(b, a, s.previous, mode == "quoted", *order)
                assert len(original) == 1 or len(winners) == 1, (b, a, s, order)
                if len(winners) > 1:
                    assert mode == "quoted"
                    stats["new_ties"] += 1
                if blank:
                    stats["new_empty"] += 1
                if 0 < fill < order[2]:
                    assert winners == (order[1],)
                for i, direction in ((0, "low"), (-1, "high")):
                    if original[i] == 0:
                        answer[mode, direction, order].add((fill, winners[i]))
                # 故意放开末级方向，直接核对是否多报。候选模型前后保持一致。
                for price in winners:
                    answer[mode, "either", order].add((fill, price))
        for order in orders:
            assert answer[mode, "either", order] == (answer[mode, "low", order] |
                                                      answer[mode, "high", order])
    return answer


def audit(s, orders, stats):
    expected = exact(s, orders, stats)
    stats["snapshots"] += 1
    stats["R_sign", (s.R > 0)-(s.R < 0)] += 1
    for tie in ("low", "high", "either"):
        assert compatible(s, tie=tie) == {mode for mode in ("dense", "quoted")
                                          if expected[mode, tie, orders[0]]}
        for order in orders:
            side, k, q = order
            x = expected["dense", tie, order]
            y = expected["quoted", tie, order]
            for mode, truth in (("dense", x), ("quoted", y), ("union", x | y)):
                result = support(s, k, q, side=side, mode=mode, tie=tie)
                obs = result.pairs()
                stats["checks"] += 1
                stats["incompatible"] += int(not truth)
                assert obs == truth, (s, order, mode, tie, "missing", truth-obs, "extra", obs-truth)
                volumes = {v for v, _ in truth}
                bounds = (min(volumes), max(volumes)) if volumes else None
                assert result.bounds == bounds
                if bounds and bounds[1]-bounds[0]+1 != len(volumes):
                    stats["holes"] += 1
                for positive in (False, True):
                    amounts = [v*(1000+p) for v, p in truth if v or not positive]
                    assert result.gross_ticks(1000, filled_only=positive) == (
                        (min(amounts), max(amounts)) if amounts else None)
                for v in {0, 1, q//2, q-1, q} | volumes:
                    for p in range(-s.J, s.H+1):
                        assert result.has(v, p) == ((v, p) in truth)
    return expected


def generated(rng, i):
    h = rng.choice((1, 2, 3, 5, 7, 100))
    J = rng.randint(0, 1 if h == 100 else 3)
    H = rng.randint(0, 4)
    N = rng.randint(1, 3)
    S = max(1, N*h+rng.choice((-h, -1, 0, 1, h)))
    if h == 100 and J:
        S = rng.choice((h-1, h, h+1, 2*h))
    z = rng.randint(0, 2) if J else 0
    a = rng.randint(0, 3) if H else 0
    d = rng.randint(-J, H)
    b0 = rng.randint(max(0, N-S//h), N) if H else N
    a0 = rng.randint(max(0, S-N*h), S) if J else S
    u = sum(rng.randint(1, H) for _ in range(N-b0))-sum(rng.randint(1, J) for _ in range(z))
    v = sum(rng.randint(1, H) for _ in range(a))-sum(rng.randint(1, J) for _ in range(S-a0))
    if i % 7 == 0:
        u += rng.randint(0, 3)
        v -= rng.randint(0, 3)
    U = (u-rng.randint(0, 2), u+rng.randint(0, 4))
    V = (v-rng.randint(0, 4), v+rng.randint(0, 2))
    s = Snapshot(J, H, h, min(S, N*h), S-N*h, (N+z)*h, S+a, U, V, d)
    orders = [("buy", rng.randint(0, H), h*rng.randint(1, 4)),
              ("sell", -rng.randint(0, J), rng.randint(1, 3*h+2)),
              ("sell", -J, rng.randint(1, 2*h+1)), ("buy", H, 2*h)]
    return s, list(dict.fromkeys(orders))


def main_test():
    stats = Counter()
    # 非零买余，旧簿两端同距。原买价0、2各一手，卖价0、2各两股。
    tied = Snapshot(0, 2, 2, 2, -2, 4, 4, (2, 2), (4, 4), 1)
    orders = [("buy", k, q) for k in (0, 1, 2) for q in (2, 4)]
    expected = audit(tied, orders, stats)
    assert not expected["quoted", "high", orders[0]]
    assert expected["quoted", "low", orders[0]] == {(0, 2)}
    # 旧簿唯一选0，新增买单后两端0与2等距。
    fresh = Snapshot(0, 2, 2, 2, 2, 2, 6, (0, 0), (4, 4), 1)
    after = audit(fresh, orders, stats)
    assert after["quoted", "low", ("buy", 2, 4)] == {(4, 0)}
    assert after["quoted", "high", ("buy", 2, 4)] == {(4, 2)}
    assert after["dense", "either", ("buy", 2, 4)] == {(4, 1)}
    # 另加每笔卖单须为3的倍数的域外假设。原模型只约束买方整手，卖方可有余股。
    s = Snapshot(1, 2, 2, 4, 2, 4, 9, (1, 2), (3, 6), 0)
    order = ("buy", 1, 8)
    free = audit(s, [order], stats)
    constrained = exact(s, [order], Counter(), ask_lot=3)
    for mode in ("dense", "quoted"):
        assert free[mode, "either", order] == {(f, 1) for f in range(2, 8)}
        assert constrained[mode, "either", order] == {(f, 1) for f in (2, 4, 5, 7)}
    rng = Random(2026122605)
    for i in range(500):
        snap, probes = generated(rng, i)
        audit(snap, probes, stats)
    print(dict(stats))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("使用默认断言设置")
    main_test()
