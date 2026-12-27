"""基本模型的独立逐股复算。可加 --more 做补充扫描。"""
from collections import defaultdict
from itertools import combinations_with_replacement as choose, product
from random import Random
from pathlib import Path
from time import perf_counter
import sys

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
from support import Snapshot, support, moment_bounds, compatible


def auction(buy, ask, ticks, order=None):
    """原始单位队列直接配对，再扫描每档。这里不使用 support.py 的条件分支。"""
    b = [(x, False) for x in buy]
    a = [(x, False) for x in ask]
    if order:
        side, limit, size = order
        (b if side == "buy" else a).extend([(limit, True)]*size)
    b.sort(key=lambda x: (-x[0], x[1]))
    a.sort()
    fill = matched = 0
    for (x, us), (y, them) in zip(b, a):
        if x < y:
            break
        matched += 1
        fill += int(us or them)
    assert matched > 0
    quotes = {p for p, _ in a+b}
    pool = {}
    for p in ticks:
        nb = sum(x >= p for x, _ in b)
        na = sum(x <= p for x, _ in a)
        if min(nb, na) != matched:
            continue
        if sum(x > p for x, _ in b) > matched or sum(x < p for x, _ in a) > matched:
            continue
        pool[p] = abs(nb-na)
    assert pool and pool.keys() & quotes
    return fill, pool, quotes


def price(run, previous, model, direction):
    _, pool, quotes = run
    allowed = pool if model == "dense" else pool.keys() & quotes
    return min(allowed, key=lambda p: (pool[p], abs(p-previous), p if direction=="low" else -p))


def bucket(x, width):
    start = x//width*width
    return start, start+width-1


def audit(J, H, h, N, S, z, a, *, all_previous=True):
    """枚举非负档 N 手买、非正档 S 单位卖、负档 z 手买、正档 a 单位卖。"""
    ticks = range(-J, H+1)
    Q, R = min(N*h, S), S-N*h
    queries = [("buy", j, q) for j in range(H+1) for q in (h, (N+1)*h)]
    queries += [("sell", -j, q) for j in range(J+1) for q in (1, h+1)]
    prevs = ticks if all_previous else sorted({-min(J, 1), 0, min(H, 1)})
    # 末级方向由物理价格定义。固定一个方向，同时解释原快照和追加结果。
    options = list(product(prevs, ("dense", "quoted"), ("low", "high")))
    expected = defaultdict(lambda: [set() for _ in queries])
    books = replays = 0
    for neg, nonneg, nonpos, pos in product(
            choose(range(-J, 0), z), choose(range(H+1), N),
            choose(range(-J, 1), S), choose(range(1, H+1), a)):
        books += 1
        buy, ask = (neg+nonneg)*h, nonpos+pos
        old = auction(buy, ask, ticks)
        keys = [(bucket(sum(neg+nonneg), w), bucket(sum(ask), w)) for w in (1, 3)]
        valid = []
        for opt in options:
            # 不解释原价的组也要保留。若没有任何簿相容，答案应为空。
            groups = [expected[uv+opt] for uv in keys]
            if price(old, *opt) == 0:
                valid.append((opt, groups))
        if not valid:
            continue
        for i, order in enumerate(queries):
            trial = auction(buy, ask, ticks, order)
            replays += 1
            for opt, groups in valid:
                pair = trial[0], price(trial, *opt)
                for group in groups:
                    group[i].add(pair)

    wrong_old = total = holes = 0
    for (U, V, prev, model, tie), answers in expected.items():
        snap = Snapshot(J,H,h,Q,R,(N+z)*h,S+a,U,V,prev)
        assert (model in compatible(snap, tie=tie)) == bool(answers[0])
        for (side, limit, q), wanted in zip(queries, answers):
            total += 1
            got = support(snap, limit, q, side=side, mode=model, tie=tie)
            pairs = got.pairs()
            detail = snap, side, limit, q, model, tie
            assert pairs == wanted, (detail, "遗漏", wanted-pairs, "多出", pairs-wanted)
            if not wanted:
                wrong_old += 1
                assert got.bounds is None, detail
                continue
            fs = {f for f, p in wanted}
            holes += len(fs) < max(fs) - min(fs) + 1
            assert got.bounds == (min(fs), max(fs)), detail
            assert all(got.has(f, p) for f, p in wanted), detail
            for require_fill in (False,True):
                costs = [f*(1000+p) for f,p in wanted if f or not require_fill]
                assert got.gross_ticks(1000,filled_only=require_fill) == (
                    (min(costs),max(costs)) if costs else None), detail
    return books, replays, total, wrong_old, holes


def random_witnesses():
    """固定种子生成大手长旧簿，先独立定价再取摘要。只检验真值不漏，不据此判断无多项。"""
    rng = Random(20261226)
    checked = 0
    for _ in range(240):
        J, H = rng.randint(1, 6), rng.randint(1, 6)
        ticks = range(-J,H+1)
        h = 100
        buy = [H]*h
        ask = [-J]*rng.randint(1, 110)
        for _ in range(rng.randint(1, 5)):
            buy.extend([rng.choice(ticks)]*h)
        for _ in range(rng.randint(1, 6)):
            ask.extend([rng.choice(ticks)]*rng.randint(1,150))
        mode, tie = rng.choice(("dense","quoted")), rng.choice(("low","high"))
        prev = rng.choice(ticks)
        p = price(auction(buy,ask,ticks),prev,mode,tie)
        D = sum(x>=p for x in buy)
        S = sum(x<=p for x in ask)
        U = sum(x-p for x in buy)//h
        V = sum(x-p for x in ask)
        width = rng.choice((1,3,11))
        snap = Snapshot(J+p,H-p,h,min(D,S),S-D,len(buy),len(ask),
                        bucket(U,width),bucket(V,width),prev-p)
        assert mode in compatible(snap,tie=tie)
        for side, limit, size in (("buy",rng.randint(p,H),h*rng.randint(1,4)),
                                  ("sell",rng.randint(-J,p),rng.randint(1,303))):
            run = auction(buy,ask,ticks,(side,limit,size))
            f, x = run[0], price(run,prev,mode,tie)-p
            got = support(snap,limit-p,size,side=side,mode=mode,tie=tie)
            assert got.has(f,x), (snap,side,limit-p,size,mode,tie,f,x)
            checked += 1
    return checked


def concrete():
    """正文的手算例和价格精度边界。"""
    U = moment_bounds(20,"10.0010","0.00005","10.00")
    V = moment_bounds(2099,"10.0000","0.00005","10.00")
    assert (U,V) == ((2,2),(-10,10))
    s = Snapshot(100,100,100,2000,99,2000,2099,U,V)
    assert compatible(s) == {"dense","quoted"}
    for mode in ("dense","quoted","union"):
        ans = support(s,2,2000,mode=mode)
        assert ans.pairs() == {(1999,2),(2000,1)}
        assert ans.gross_ticks(1000) == (2002000,2002998)
    assert not ans.has(1999,1) and not ans.has(2000,2)
    # 逐笔展开检验两种候选。卖单总矩取 0。
    for b, expected in (([0]*1900+[2]*100,(1999,2)),([0]*1800+[1]*200,(2000,1))):
        a = [0]*2099
        for mode in ("dense","quoted"):
            assert price(auction(b,a,range(-100,101)),0,mode,"low") == 0
            new = auction(b,a,range(-100,101),("buy",2,2000))
            assert (new[0],price(new,0,mode,"low")) == expected
    s = Snapshot(100,100,100,1000,50,1000,1050,(2,2),(0,0))
    assert support(s,2,1000).pairs() == {(950,2),(1000,1)}
    assert support(s,0,100).pairs() == {(50,0)}
    s = Snapshot(100,100,100,100,-100,200,200,(100,100),(10000,10000))
    assert compatible(s) == {"quoted"}
    assert support(s,1,200,mode="dense").bounds is None
    assert support(s,1,200).pairs() == {(0,100)}
    assert support(s,1,100).pairs() == {(0,1)}
    assert support(s,0,100).pairs() == {(0,100)}
    s = Snapshot(100,100,100,50,-50,300,50,(-6,-6),(-5000,-5000))
    assert support(s,-2,73,side="sell").pairs() == {(50,-2),(73,-2),(73,-1)}
    # 卖方反射和同距方向不能各自选一次。
    s = Snapshot(99,101,100,100,0,100,100,(2,2),(0,0),1)
    assert support(s,0,100,mode="quoted",tie="high").bounds is None
    assert support(s,0,100,mode="quoted",tie="low").pairs() == {(0,2)}
    assert support(s,0,100,mode="dense").bounds is None
    assert support(s,0,50,side="sell",mode="quoted",tie="low").pairs() == {(0,0)}
    assert support(s,0,50,side="sell",mode="quoted",tie="high").bounds is None
    for width, cut in (("0.005",200),("0.00005",20000)):
        for n in (cut-1,cut,cut+1):
            for closed in (True,False):
                U = moment_bounds(n,"11.00",width,"10.00",closed_left=closed)
                s = Snapshot(100,100,100,100*n,0,100*n,100*n,U,(0,0))
                assert support(s,1,100).bounds == (0,100 if n>=cut+int(not closed) else 0)
    for n in (1,2,3,100,10**7):
        U = moment_bounds(n,"10.00","0.005","10.00")
        s = Snapshot(100,100,100,100*n,0,100*n,100*n,U,(0,0))
        assert support(s,1,100).bounds == (100,100)
    # 精度很低且询量超过卖量，保留总量截断。
    assert support(Snapshot(1,1,100,100,0,100,100,(-1,3),(0,0)),1,200).bounds == (0,100)
    # 输入矩不相容。
    assert support(Snapshot(2,2,100,100,0,100,100,(4,4),(0,0)),1,100).bounds is None
    # 总簿极大，查询仍在本例单笔假设内。不展开 10 亿股旧单。
    s = Snapshot(100,100,100,10**9,50,10**9,10**9+50,(5000000,15000000),(0,0))
    ans = support(s,1,10**6)
    assert ans.bounds == (50,10**6) and ans.full == {0}
    assert ans.has(999950,1) and not ans.has(999951,1)
    assert ans.gross_ticks(1000) == (50050,999950*1001)


BASE = (
    (0,1,2,1,1,0,0), (1,0,2,1,3,1,0), (0,2,2,2,2,0,2), (2,0,1,1,2,1,0),
    (1,1,2,2,3,1,2), (2,2,1,2,2,1,1), (2,2,2,2,2,1,2),
    (2,2,2,1,3,1,2), (2,2,2,1,2,2,1), (1,3,3,1,2,1,2),
    (3,1,3,1,4,2,0), (1,4,1,2,1,1,2), (4,1,1,1,2,2,1),
)
MORE = (
    (3,3,1,2,2,2,2), (3,3,2,2,3,1,2), (3,3,2,1,4,2,1), (3,3,3,1,3,1,2),
    (1,5,2,3,4,0,3), (5,1,2,1,4,3,0), (2,4,3,2,3,0,3), (4,2,3,1,6,2,0),
    (0,3,100,2,110,0,2), (0,3,100,2,299,0,2), (3,1,100,1,4,2,1),
)


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("请勿用 -O，需启用核验断言")
    start = perf_counter()
    concrete()
    print("手算与精度测试通过")
    if "--more" in sys.argv:
        print("固定种子的整手和余股单向覆盖", random_witnesses())
    print("参数 (J,H,h,N,S,z,a)    旧簿、追加重撮合、联合对照组、原价不相容组、获配量有缺口组")
    totals = [0]*5
    for case in BASE + (MORE if "--more" in sys.argv else ()):
        row = audit(*case, all_previous=case in BASE)
        totals = [x+y for x,y in zip(totals,row)]
        print(case,row, flush=True)
    print("合计", tuple(totals), "耗时 %.3f 秒" % (perf_counter()-start))
