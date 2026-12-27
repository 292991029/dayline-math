"""三股摘要下的八行证书。金额、档距均以同一整数单位表示，无文件依赖。"""
from bisect import bisect_left
from collections import Counter
from fractions import Fraction as F
from itertools import product
from random import Random

if not __debug__:
    raise RuntimeError("核验需要保留断言")

S = range(3)


def replace(x, i, t):
    return x[:i]+(t,)+x[i+1:]


def audit(b, w, W, o, c, path):
    """由首末、高低和所有有序对重新算分，不采用构造时的峰谷信息。"""
    assert path[0] == o and path[-1] == c and len(path) <= 10
    for i, col in enumerate(zip(*path)):
        assert min(col) == 0 and max(col) == W[i]
        assert all(0 <= x <= W[i] and x % w[i] == 0 for x in col)
    vals = [b+sum(x) for x in path]
    seqs = [vals]+[[a-x[i]+o[i] for a, x in zip(vals, path)] for i in S]
    def exact(v):
        num, den = 0, 1
        for j, x in enumerate(v):
            for y in v[j:]:
                if (x-y)*den > x*num:
                    num, den = x-y, x
        return F(num, den)
    return tuple(exact(v) for v in seqs)


def merge(o, c, b, r, blocks):
    """不合并不同有序对的内部端点。重复出现的同一报价也按不同位置计费。"""
    rows, needs = [], []
    for block in blocks:
        if len(block) == 2:
            x, y = block
            block = (() if x == o else (x,)) + (() if y == c else (y,))
        for j, x in enumerate(block):
            needs.append({len(rows)-1} if j else set())
            rows.append(x)
    assert len(rows) <= 8
    a = [b+sum(x) for x in rows]
    p, q = r.as_integer_ratio()
    for i, x in enumerate(a):
        needs[i].update(j for j, y in enumerate(a) if q*y < p*x)
    order = []
    while len(order) < len(rows):
        done = set(order)
        options = [j for j, req in enumerate(needs) if j not in done and req <= done]
        assert options, "片段合并出现有向环"
        order.append(min(options, key=a.__getitem__))
    return [o]+[rows[j] for j in order]+[c]


def top(v, left):
    p, q, j, k, low, t = 0, 1, 0, 0, len(v)-1, len(v)-1
    for h in reversed(range(len(v))):
        while t >= left[h]:
            if v[t] < v[low]:
                low = t
            t -= 1
        if (v[h]-v[low])*q > v[h]*p:
            p, q, j, k = v[h]-v[low], v[h], h, low
    return F(p, q), j, k


def fees(i, rows, v, left, o, c, W, theta, slow=False):
    """同一类谷只保留 B_i 最小者。另可穷举全部对交叉核对。"""
    r, d = (1-theta).as_integer_ratio()
    best, low, high = (9, None), None, None
    t = len(rows)-1
    tail = {}
    for j in reversed(range(len(rows))):
        x = rows[j]
        if not slow:
            while t >= left[j]:
                y = rows[t]
                kind = y == c, y[i] == 0, y[i] == W[i]
                if kind not in tail or v[t] < v[tail[kind]]:
                    tail[kind] = t
                t -= 1
        for k in (range(left[j], len(rows)) if slow else tail.values()):
            if d*v[k] > r*v[j]:
                continue
            y = rows[k]
            used = {o[i], c[i], x[i], y[i]}
            extra = {0, W[i]}-used
            price = (x != o)+(y != c)+len(extra)
            if price < best[0]:
                best = price, ((x, y), extra)
            if W[i] in (o[i], c[i], y[i]):
                low = (x, y)
            if 0 in (o[i], c[i], x[i]):
                high = (x, y)
    assert best[0] <= 3
    if best[0] == 3:
        assert low or high
    return best, low, high


def construct(w, W, b, o, c, d, exact=True, slow=False):
    """给出 (逐项不限长上界, 每列单算行数, 使用的分支, 完整见证路径)。"""
    w, W, o, c = map(tuple, (w, W, o, c))
    assert b > 0 and min(w) >= 1 and len(w) == len(W) == len(o) == len(c) == 3
    assert isinstance(d, F) and 0 <= d < 1
    assert all(0 <= z <= W[i] and z % w[i] == W[i] % w[i] == 0
               for i in S for z in (o[i], c[i]))
    A = lambda x: b+sum(x)
    O, C = A(o), A(c)
    p, q = (1-d).as_integer_ratio()
    if p*O > q*C:
        return None
    grids = [range(0, W[i]+1, w[i]) for i in S]
    rows = sorted((x for x in product(*grids) if p*O <= q*A(x) and p*A(x) <= q*C), key=A)
    extremes = {(i, val): [x for x in rows if x[i] == val] for i in S for val in (0, W[i])}
    if not all(extremes.values()):
        return None
    vals = list(map(A, rows))
    left = [bisect_left(vals, (p*x+q-1)//q) for x in vals]
    V = [[m-x[i]+o[i] for x, m in zip(rows, vals)] for i in S]
    a, u, v = top(vals, left)
    if exact and a != d:
        return None
    r, anchor = 1-a, (rows[u], rows[v])
    lam, mu = r*O, C/r
    span = mu-lam
    assert all(lam <= x <= mu for x in vals)
    assert all(r*vals[j] <= vals[t] for j, t in enumerate(left))
    caps = (a, *(top(v, left)[0] for v in V))
    theta = min(caps)
    if slow:
        assert caps == tuple(max(F(v[j]-v[k], v[j]) for j in range(len(rows))
                                 for k in range(len(rows)) if q*vals[k] >= p*vals[j])
                             for v in (vals, *V))
    blocks = [anchor]
    cost = ()

    def finish(branch):
        path = merge(o, c, b, r, blocks)
        got = audit(b, w, W, o, c, path)
        assert got[0] == a and min(got) == theta and all(z <= z0 for z, z0 in zip(got, caps))
        return caps, cost, branch, path

    if theta == 0:
        blocks.extend((v[0],) for v in extremes.values())
        return finish("零目标")
    analysis = [fees(i, rows, V[i], left, o, c, W, theta) for i in S]
    if slow:
        for i in S:
            z = fees(i, rows, V[i], left, o, c, W, theta, slow=True)
            fmt = lambda e: (e[0][0], bool(e[1]), bool(e[2]))
            assert fmt(z) == fmt(analysis[i])
    cost = tuple(z[0][0] for z in analysis)
    I = [W[i]-o[i] for i in S]
    T = [i for i in S if cost[i] == 3]
    low = {i: analysis[i][1] for i in T if analysis[i][1]}
    high = {i: analysis[i][2] for i in T if analysis[i][2]}
    assert len(set(high)-set(low)) <= 1
    for i in T:
        assert I[i] < span and w[i] < span
        if i in low:
            assert A(extremes[i, 0][0]) > O and a*O < o[i]
            assert 0 < c[i] < C-lam+a*o[i]
        if i in high:
            assert A(extremes[i, W[i]][-1]) < C and W[i]-c[i] > a*mu and O+I[i] < C
    for j in S:
        if o[j] > a*O:
            assert any(cost[i] <= 2 and i != j for i in S)

    def ordinary(i):
        pair, extra = analysis[i][0][1]
        blocks.append(pair)
        blocks.extend((extremes[i, t][0],) for t in sorted(extra))

    def cross(hi, lo):
        options = [x for x in extremes[hi, W[hi]] if x[lo] == 0]
        assert options
        return options[-1]

    if min(W) == 0 or sum(cost) <= 6:
        for i in S:
            if W[i]:
                ordinary(i)
        return finish("逐列")
    if low:
        i = min(low)
        L = extremes[i, 0][0]
        j = next(j for j in S if L[j] > o[j])
        k = 3-i-j
        assert w[j] > A(L)-lam and cost[j] <= 2
        h = replace(L, j, W[j])
        assert A(h) < lam+I[j]
        blocks.append(low[i])
        if A(h) <= mu or w[k] <= span:
            if A(h) > mu:
                h = cross(j, i)
            blocks.append((h,))
            if o[j] and c[j]:
                blocks.append((extremes[j, 0][0],))
            ordinary(k)
            return finish("低点同用")
        assert I[j] > span and cost[j] == cost[k] == 2
        # Since a j-high always qualifies from o, q_j = 2 requires o_j > 0.
        # If o_k were high, maximizing A with j low would also qualify i.
        assert o[j] >= w[j] > a*O
        if o[k] == W[k]:
            contradiction = replace(replace(o, i, W[i]), j, 0)
            assert lam <= A(contradiction) < lam+I[i] < mu
            assert A(contradiction)-I[i] <= lam
            raise AssertionError('a two-row certificate contradicts q_i = 3')
        blocks.extend([(L,), (cross(k, j),), (extremes[k, 0][0],), (extremes[j, W[j]][0],)])
        return finish("低点转交叉")
    i, = T
    h = extremes[i, W[i]][-1]
    j = next(j for j in S if c[j] > h[j])
    k = 3-i-j
    D = mu-A(h)
    assert w[j] > D > a*mu
    blocks.append(high[i])
    if c[j] >= o[j]:
        z = replace(h, j, 0)
        if A(z) >= lam or w[k] <= span or o[k] == W[k]:
            if A(z) < lam:
                assert c[j] > span
                z = cross(i, j)
            blocks.extend([(z,), (extremes[j, W[j]][0],)])
            ordinary(k)
            return finish("高点同用")
        blocks.extend([(h,), (cross(k, j),), (extremes[j, W[j]][0],), (extremes[k, 0][0],)])
        return finish("高点转交叉")
    assert I[k] >= c[k]-o[k] > W[i]-c[i]+o[j]-c[j] >= w[i]+w[j]
    peak = extremes[k, W[k]][0]
    assert A(peak)-I[k] <= lam
    if w[j] <= span or o[j] == W[j]:
        blocks.extend([(peak,), (cross(i, k),)])
        ordinary(j)
        return finish("高点换列")
    blocks.extend([(h,), (peak,), (cross(j, k),), (extremes[j, 0][0],)])
    return finish("高点换列交叉")


def hand_cases():
    """重算主例七行时的两种后选值，并核对实际可达的上限。"""
    w, W, o = (1, 1, 2), (20,)*3, (12,)*3
    d, b = F(39, 839), 800
    anchor = [(19, 0, 20), (0, 0, 0)]
    arms = [[(0, 20, 20), (20, 0, 0)], [(20, 0, 20), (0, 20, 0)],
            [(20, 20, 0), (0, 0, 20)]]
    U = F(40, 852)
    for i, arm in enumerate(arms):
        out = audit(b, w, W, o, o, [o]*4+anchor+arm+[o])
        assert out[0] == d and out[i+1] == U
    equal = [o, o]+anchor+arms[0]+arms[2]+[o]
    capped = [o, o, (0, 20, 20), (1, 0, 0)]+arms[1]+arms[2]+[o]
    assert audit(b, w, W, o, o, equal) == (d, U, F(39, 851), U)
    assert audit(b, w, W, o, o, capped) == (F(39, 840), U, U, U)
    assert F(40, 860) > d > F(39, 840) > F(39, 851)
    result = construct(w, W, b, o, o, d)
    assert result[0] == (d, U, U, U) and len(result[-1]) == 10
    looser = d+F(1, 100000000)
    assert construct(w, W, b, o, o, looser, exact=False)[0] == result[0]
    assert construct(w, W, b, o, o, looser, exact=True) is None
    print("三股下界，七行后选值", min(audit(b, w, W, o, o, capped)),
          min(audit(b, w, W, o, o, equal)), "八行共同值", d)
    examples = [
        ((25, 142, 147), (50, 426, 441), 31400, (25, 142, 147),
         (25, 284, 147), F(15, 31851)),
        ((9, 49, 51), (18, 147, 102), 109, (9, 49, 51), (9, 98, 51), F(5, 225)),
        ((14, 68, 90), (42, 272, 270), 17200, (28, 68, 180),
         (14, 204, 90), F(2, 17486)),
        ((5, 34, 35), (20, 136, 105), 74, (10, 34, 70),
         (5, 102, 35), F(3, 194)),
        ((8, 35, 36), (24, 140, 144), 7900, (16, 70, 36),
         (0, 35, 108), F(1, 2011)),
        ((8, 35, 36), (24, 140, 144), 7900, (16, 70, 36),
         (8, 35, 108), F(1, 2011)),
        ((6, 35, 53), (12, 210, 212), 9400, (6, 35, 159),
         (0, 105, 106), F(1, 4806)),
    ]
    for v, branch in zip(examples, ("高点同用", "低点同用", "低点转交叉",
                                   "低点同用", "高点换列交叉", "高点换列",
                                   "高点转交叉"), strict=True):
        out = construct(*v, slow=True)
        assert out[1] == (3, 2, 2) and out[2] == branch
        print("逐列费用", out[1], "合用", out[2], "内部行", len(out[3])-2)
    empty = (0, 0, 0)
    assert construct(w, empty, b, empty, empty, F(0))[0] == (0,)*4
    assert construct((1, 1, 1), (0, 3, 3), 100, (0, 1, 1), (0, 1, 1), F(3, 103))
    assert construct((2, 4, 5), (2, 4, 5), 100, (2, 4, 5), empty, F(0)) is None


def random_grids():
    rng = Random(72204)
    cnt = Counter()
    for z in range(8000):
        if rng.randrange(2):
            g, h = rng.randint(2, 95), rng.randint(2, 30)
            w = (rng.randint(1, h), g, g+rng.randint(1, h))
        else:
            w = tuple(sorted(rng.sample(range(1, 110), 3)))
        sizes = [rng.randint(2, 4) for i in S]
        sizes[2] = rng.randint(3, 6)
        b = sum(w)*rng.choice((1, 2, 20, 100, 1000))
        grids = [list(range(0, (k+1)*t, t)) for k, t in zip(sizes, w)]
        W = tuple(col[-1] for col in grids)
        inner = rng.randrange(2)
        o, c = sorted((tuple(rng.choice(col[inner:len(col)-inner]) for col in grids)
                       for _ in range(2)), key=sum)
        if rng.randrange(20) == 0:
            o = c
        values = sorted({sum(x) for x in product(*grids)})
        x = rng.randint(max(bisect_left(values, sum(o)), 1),
                        min(len(values)-1, values.index(sum(c))+1))
        y = rng.randint(max(0, x-rng.choice([1, 1, 2, 3, 5])), min(x-1, values.index(sum(c))))
        d = F(values[x]-values[y], b+values[x])
        if z % 4 == 3:
            d += F(1, 10**10)
        out = construct(w, W, b, o, c, d, exact=z % 4 != 3, slow=z < 250)
        if out is None:
            cnt["不相容"] += 1
            continue
        cnt[out[2]] += 1
        if z < 250:
            cnt["另逐对比对"] += 1
        if out[0][0] < d:
            cnt["上限未取等"] += 1
    assert (cnt["不相容"], cnt["上限未取等"]) == (5553, 629)
    print("随机小格 8000", dict(cnt))


def exhaustive():
    """遍历 w 和档数各取 1,2，忽略股票重命名，b=100*sum(w)。
    相容的正精确值必须可写成某对原金额的回撤。零值只取首额这一个等号对。
    """
    from itertools import combinations_with_replacement
    cnt = Counter()
    for shape in combinations_with_replacement(product((1, 2), (1, 2)), 3):
        w = tuple(t for t, _ in shape)
        W = tuple(k*t for t, k in shape)
        b = 100*sum(w)
        rows = list(product(*(range(0, U+1, t) for U, t in zip(W, w))))
        sums = sorted({b+sum(x) for x in rows})
        for p, q in combinations_with_replacement(sums, 2):
            d = 1-F(p, q)
            for o in rows:
                O = b+sum(o)
                if (p == q and O != p) or O > q or O*p > (b+sum(W)-max(W))*q:
                    continue
                for c in rows:
                    C = b+sum(c)
                    if C < p or C*q < (b+max(W))*p or C*q < O*p:
                        continue
                    cnt["必要条件预筛后"] += 1
                    result = construct(w, W, b, o, c, d)
                    if result is None:
                        continue
                    cnt["相容"] += 1
                    cnt[result[2]] += 1
    assert (cnt["必要条件预筛后"], cnt["相容"]) == (98639, 98600)
    print("小格穷举", dict(cnt))


def run(full=False):
    hand_cases()
    random_grids()
    if full:
        exhaustive()
