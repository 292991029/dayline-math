"""正整数报价上的凸链、双行块、贪心坏例与随机短表。"""
from fractions import Fraction as F
from functools import lru_cache
from itertools import combinations, product
from math import gcd, lcm
from random import Random

if not __debug__:
    raise RuntimeError("请保留断言")


def dot(a, b):
    return sum(v*t for v, t in zip(a, b))


def actions(w, s=2):
    for size in range(s+1):
        for J in combinations(range(len(w)), size):
            for value in product(*(range(1, w[i]+1) for i in J)):
                k = [0]*len(w)
                for i, z in zip(J, value):
                    k[i] = z
                yield tuple(k)


def amounts(rows, w, k):
    cash = dot(rows[0], k)
    stock = tuple(t-z for t, z in zip(w, k))
    return [cash + dot(p, stock) for p in rows]


def cents(raw):
    scale = lcm(*(F(p).denominator for row in raw for p in row))
    ans = [tuple(int(p*scale) for p in row) for row in raw]
    assert all(10*abs(x-y) < y for row in ans for x, y in zip(row, ans[0]))
    return ans


def block(P, w, tau, j, form):
    c, a = form
    Lw = c+dot(a, w)
    assert Lw < 0
    return [(P+j,)*len(w), tuple(P+(1-tau)*j+tau*sum(w)*P*x/(-Lw) for x in a)]


def cutoff(v, a, b, tau):
    return (tau.denominator-tau.numerator)*v[a]-tau.denominator*v[b]


def root3(x):
    lo, hi = 0, x+1
    while hi-lo > 1:
        mid = (lo+hi)//2
        if mid**3 <= x:
            lo = mid
        else:
            hi = mid
    return lo


def chain(u, v):
    assert 1 <= u <= v
    A, B = (1, u) if v >= u*u else (root3(u*u//v), root3(v*v//u))
    edges = sorted((F(y, x), x, y) for x in range(1, A+1)
                   for y in range(1, B+1) if gcd(x, y) == 1)
    assert 4*len(edges) >= A*B and A*A*B <= u and A*B*B <= v
    assert (16*len(edges))**3 >= min(u**3, u*v)
    out = []
    a = b = 0
    for j, (s, x, y) in enumerate(edges):
        a, b = a+x, b+y
        slope = (s+edges[j+1][0])/2 if j+1 < len(edges) else s+1
        out.append((a, b, slope))
    return out


def convex_points(shape, mode):
    """返回凸位置点和各自的严格暴露方向，不要求点数已是所在盒内的最大值。"""
    if mode == "chain":
        return [((x, y), (slope, -1)) for x, y, slope in chain(*shape)]
    if mode == "sphere":
        assert shape == (7, 7, 7)
        return [(tuple(4+t for t in z), z) for z in product(range(-3, 4), repeat=3)
                if dot(z, z) == 9]
    assert mode == "corners"
    return [(x, tuple(-1 if t == 1 else 1 for t in x))
            for x in product(*(sorted({1, t}) for t in shape))]


def support_test(w, s, mode):
    """存在三手以上坐标时，将基准式的见证改为非顶点，所有顶点各有排除式。"""
    n = len(w)
    assert 1 <= s < n and min(w) > 0
    forms, tests = [], []
    for J in combinations(range(n), s):
        J = sorted(J, key=w.__getitem__)
        shape = tuple(w[i] for i in J)
        pts = convex_points(shape, mode)
        corners = convex_points(shape, "corners")
        if len(pts) <= len(corners):
            pts = corners
        if max(shape) < 3:
            base = pts[0][0]
        elif len(pts) == len(corners):
            base = (1,)*(s-1)+(2,)
        else:
            a, b = next((x, y) for (x, _), (y, _) in combinations(pts, 2)
                        if all((t-u) % 2 == 0 for t, u in zip(x, y)))
            base = tuple((x+y)//2 for x, y in zip(a, b))
        selected = [(base, None)]+[(v, g) for v, g in pts if v != base]
        assert len(selected) == len(pts)+int(max(shape) >= 3)
        for h, (v, g) in enumerate(selected):
            k = [0]*n
            for i, z in zip(J, v):
                k[i] = z
            tests.append((tuple(k), len(forms), h == 0))
            if h == 0:
                forms.append((0, tuple(-int(i not in J) for i in range(n))))
            else:
                margin = min([F(1)]+[dot(v, g)-dot(x, g) for x, _ in selected if x != v])
                assert margin > 0
                c = F(margin)/2-dot(v, g)
                penalty = 1+max(0, c+sum(t*max(a, 0) for t, a in zip(shape, g)))
                g0 = [-penalty]*n
                for i, z in zip(J, g):
                    g0[i] = z
                forms.append((c, tuple(g0)))
    P = 20*(len(forms)+2)
    T = max([F(1), *(abs(F(x)/(c+dot(a, w))) for c, a in forms for x in a)])
    tau = F(1)/(4*sum(w)*P*T)
    raw = [(P,)*n]
    for j, form in enumerate(forms, 1):
        raw.extend(block(P, w, tau, j, form))
    rows = cents(raw+[(P+len(forms)+1,)*n])
    assert all(max(rows[2*j-1]+rows[2*j]) < min(rows[2*j+1]+rows[2*j+2])
               for j in range(1, len(forms)))
    witness = {k: (j, base) for k, j, base in tests}
    assert len(witness) == len(forms)
    total = 0
    for k in actions(w, s):
        total += 1
        v = amounts(rows, w, k)
        delta = [cutoff(v, 2*j+1, 2*j+2, tau) for j in range(len(forms))]
        assert max(delta) >= 0
        if k in witness:
            j, base = witness[k]
            if base:
                assert delta[j] == 0 and max(delta[:j]+delta[j+1:]) < 0
            else:
                assert delta[j] > 0 and max(delta[:j]+delta[j+1:]) == 0
            for missing in (2*j+1, 2*j+2):
                # 真正删一行，用剩余时点的历史最高重新检查回撤。
                peak, after = v[0], -10**200
                for t, price in enumerate(v):
                    if t == missing:
                        continue
                    peak = max(peak, price)
                    after = max(after, (tau.denominator-tau.numerator)*peak-tau.denominator*price)
                assert after < 0 if base else after == 0
    print("构造", mode, "手数", w, "可改", s, "候选", total, "不可删内部行", 2*len(forms))


def greedy(covers, whole, last, weighted):
    """按一对的新增覆盖人数或每条新增行的覆盖人数比较。免费交叉对优先。"""
    kept, need = {0, last}, set(whole)
    while need:
        for (p, q), hits in covers.items():
            if p in kept and q in kept:
                need.difference_update(hits)
        if not need:
            return kept
        def gain(pair):
            extra = sum(a not in kept for a in pair)
            return len(covers[pair] & need)*(2 if weighted and extra == 1 else 1)
        choice = max(covers, key=gain)
        assert gain(choice) > 0
        kept.update(choice)
    return kept


def introductory_example():
    rows = [(10,10), (6,9), (7,7)]
    V = [amounts(rows, (1,1), k) for k in actions((1,1),1)]
    def drawdowns(ids):
        return [max([F(0)] + [1-F(v[q],v[p]) for p,q in combinations(ids,2)]) for v in V]
    whole, ends = drawdowns([0,1,2]), drawdowns([0,2])
    assert whole == [F(3,10), F(3,20), F(1,5)]
    assert ends == [F(3,10), F(3,20), F(3,20)]
    print("Introductory example: minimum 3/20 with 1 winner, then 2 winners")


@lru_cache(None)
def box_max(shape):
    """Exhaust subsets of at most nine points, using a planar monotone-chain hull."""
    if len(shape) < 2:
        return 1 if not shape else min(2,shape[0])
    assert len(shape) == 2 and max(shape) <= 3
    points = list(product(*(range(1,u+1) for u in shape)))
    def chain(seq):
        hull = []
        for p in seq:
            while len(hull)>=2:
                a,b = hull[-2:]
                turn = (b[0]-a[0])*(p[1]-a[1])-(b[1]-a[1])*(p[0]-a[0])
                if turn>0:
                    break
                hull.pop()
            hull.append(p)
        return set(hull)
    for size in range(len(points),0,-1):
        for subset in combinations(points,size):
            if len(chain(subset) | chain(reversed(subset))) == size:
                return size
    raise AssertionError('empty positive support box')


def upper_check(w, candidates, values, edges, M, winners, correct):
    """Construct both subfamilies in every positive support box and test the union.

    Each comparison is assigned an integer score. The relaxation thresholds
    belong to a proof of the bound only. Real rows use the original thresholds.
    """
    boxes = {}
    for i,k in enumerate(candidates):
        J = tuple(j for j,x in enumerate(k) if x)
        boxes.setdefault(J, []).append(i)
    kept = {0,len(values[0])-1}
    ns = nw = 0
    for J, members in boxes.items():
        cap = 2**sum(w[j] >= 2 for j in J)
        points = [candidates[i] for i in members]
        vals = [values[i] for i in members]
        scores = [[cutoff(v, a, b, M) for v in vals] for a,b in edges]
        want = {j for j,i in enumerate(members) if i in winners}
        def minimal(strict):
            # Delete redundant inequalities while preserving all integer solutions.
            masks = [sum(1 << j for j,z in enumerate(row) if (z >= 0 if strict else z > 0))
                     for row in scores]
            target = sum(1 << j for j in range(len(members)) if strict or j not in want)
            family = [i for i,mask in enumerate(masks) if mask]
            for f in tuple(family):
                covered = 0
                for i in family:
                    if i != f:
                        covered |= masks[i]
                if covered == target:
                    family.remove(f)
            return family
        strict = minimal(True) if M > 0 else []
        weak = minimal(False)
        if strict:
            limits = {i:0 for i in strict}
            witness = {}
            for f in strict:
                others = [j for j in range(len(members))
                          if all(scores[i][j] < limits[i] for i in strict if i != f)]
                witness[f] = min(others,key=scores[f].__getitem__)
                level = scores[f][witness[f]]
                assert level >= limits[f]
                limits[f] = level
            for f,j in witness.items():
                assert scores[f][j] == limits[f]
                assert all(scores[i][j] < limits[i] for i in strict if i != f)
            parities = {tuple(points[j][t] % 2 for t in J) for j in witness.values()}
            assert len(parities) == len(strict) <= cap
        weak_points = []
        for f in weak:
            j = next(j for j in range(len(members)) if scores[f][j]>0 and
                     all(scores[i][j]<=0 for i in weak if i != f))
            weak_points.append(j)
        assert len(set(weak_points)) == len(weak_points)
        for i,row in zip(weak,weak_points):
            assert all(scores[i][j]<=0 for j in weak_points if row!=j)
        assert len(weak) <= box_max(tuple(w[j] for j in J))
        for j in range(len(members)):
            assert not M or any(scores[f][j] >= 0 for f in strict)
            assert all(scores[f][j]<=0 for f in weak) == (j in want)
        ns += len(strict)
        nw += len(weak)
        for f in strict + weak:
            kept.update(edges[f])
    assert correct(kept)
    return len(boxes), ns, nw, len(kept)-2



def random_tables():
    """独立穷举短表的全部删行选择，核对两种贪心和全部候选峰谷并集。"""
    rng = Random(2612262)
    total = [0]*4
    cert = [0]*4
    cases, exact, same = 240, [0]*4, 0
    for z in range(cases):
        n, size = rng.randint(3, 5), rng.randint(4, 10)
        w = tuple(rng.randint(1, 3) for _ in range(n))
        rows = [tuple(rng.randint(993, 1007) for _ in w) for _ in range(size)]
        if z % 10 == 0:
            rows = list(zip(*(sorted(col) for col in zip(*rows))))
        elif z % 7 == 0:
            rows[-1] = rows[0]
        candidates = list(actions(w))
        V = [amounts(rows, w, k) for k in candidates]
        edges = list(combinations(range(size), 2))
        by_pair = [{e: F(v[e[0]]-v[e[1]], v[e[0]]) for e in edges} for v in V]
        top = [max(F(0), max(a.values())) for a in by_pair]
        M = min(top)
        wanted = {i for i, d in enumerate(top) if d == M}
        whole = {i for i, d in enumerate(top) if d > 0}
        cover = {e: {i for i in whole if by_pair[i][e] > M or
                     (by_pair[i][e] == M and i in wanted)} for e in edges}
        all_peaks = {0, size-1}
        for i in whole:
            all_peaks.update(max(edges, key=by_pair[i].__getitem__))
        def correct(keep):
            # 直接重算每个候选的路径回撤及最优集合。
            pairs = list(combinations(sorted(keep), 2))
            got = [max(F(0), max(a[e] for e in pairs)) for a in by_pair]
            return min(got) == M and {i for i, d in enumerate(got) if d == M} == wanted
        stats = upper_check(w,candidates,V,edges,M,wanted,correct)
        cert = [x+y for x,y in zip(cert,stats)]
        solutions = [greedy(cover, whole, size-1, flag) for flag in (False, True)]
        solutions.append(all_peaks)
        assert all(correct(x) for x in solutions)
        opt = min(len(x) for j in range(size-1) for x in combinations(range(1, size-1), j)
                  if correct({0, *x, size-1}))
        counts = [opt]+[len(x)-2 for x in solutions]
        assert all(opt <= q and q*q <= 32*len(V)*opt*opt for q in counts[1:3])
        for i, x in enumerate(counts):
            total[i] += x
            exact[i] += int(x == opt)
        same += int(len(wanted) > 1)
    assert (same,total,exact) == (38, [604,643,640,910], [240,205,206,84])
    assert cert == [2703, 2586, 2657, 843]
    print("Upper construction: boxes, strict, weak, distinct internal rows", cert)
    print("随机短表", cases, "含并列", same, "内部行合计", total, "最短次数", exact)


def greedy_test(m):
    assert m >= 4 and m % 2 == 0
    n = 2*m
    w = (1,)*n
    M = 3 + m*m//2
    P = 20*(M+2)
    tau = F(1, 4*n*P)
    rho = tau*n*P/(n-2)
    raw = [(P,)*n]
    A, B = list(range(m)), list(range(m, n))
    for j, J in enumerate((A, B), 1):
        raw.extend(block(P, w, tau, j, (0, tuple(-int(i in J) for i in range(n)))))
    for p in A:
        raw.append(tuple(P+3-2*rho*int(i == p)/(1-tau) for i in range(n)))
    for q in B:
        raw.append(tuple(P+3*(1-tau)-rho+2*rho*int(i == q) for i in range(n)))
    j = 3
    for p in A:
        for q in B[::2]:
            j += 1
            a = [-1]*n
            a[p], a[q], a[q+1] = 2, 1, 1
            raw.extend(block(P, w, tau, j, (-3, tuple(a))))
    assert j == M
    rows = cents(raw+[(P+M+1,)*n])
    K = list(actions(w))
    covers = {}
    for z, k in enumerate(K):
        v = amounts(rows, w, k)
        for a, b in combinations(range(len(rows)), 2):
            d = cutoff(v, a, b, tau)
            assert d <= 0
            if d == 0:
                covers.setdefault((a, b), set()).add(z)
    whole = set(range(len(K)))
    assert set.union(*covers.values()) == whole
    small = [(pair, group) for pair, group in covers.items() if len(group) == 1]
    twice = [(pair, group) for pair, group in covers.items() if len(group) == 2]
    big = [(pair, group) for pair, group in covers.items() if len(group) > 2]
    assert len(small) == m*m and len(twice) == m*m//2 and len(big) == 2
    taken, remain = set(), whole.copy()
    while remain:
        pair = max(covers, key=lambda t: len(covers[t] & remain))
        assert len(covers[pair] & remain) >= 2
        remain -= covers[pair]
        taken.update(pair)
    assert len(taken) == m*m+4
    for flag in (False, True):
        assert greedy(covers, whole, len(rows)-1, flag) == taken | {0, len(rows)-1}
    shared = {p for pair, _ in small for p in pair}
    assert len(shared) == 2*m
    assert len({p for pair, _ in big+twice for p in pair}) == m*m+4
    assert not shared.intersection(taken)
    assert set.union(*(g for _, g in big+small)) == whole
    if m <= 6:
        # 穷举共享行子集。剩余候选各自所在的独立区块若仍有需求就必须全取。
        best = len(rows)
        shared = sorted(shared)
        for mask in range(1 << len(shared)):
            keep = {p for i, p in enumerate(shared) if mask & (1 << i)}
            need = whole.copy()
            for (p, q), g in small:
                if p in keep and q in keep:
                    need -= g
            best = min(best, len(keep)+2*sum(bool(g & need) for _, g in big+twice))
        assert best == 2*m+4
    print("m", m, "候选", len(K), "贪心内部行", len(taken), "最优内部行", 2*m+4)


def run():
    introductory_example()
    for u in range(1, 81):
        for v in range(u, 81):
            chain(u, v)
    print("二维凸链检查", 80*81//2)
    for w in [(1, 1, 1), (1, 1, 2), (2, 3, 4), (8, 9, 20),
              (16, 16, 16), (27, 27, 27), (4, 5, 8, 9)]:
        support_test(w, 2, "chain")
    support_test((1, 1, 2, 3, 4), 3, "corners")
    support_test((7, 7, 7, 7), 3, "sphere")
    support_test((1, 2, 2, 2, 2), 4, "corners")
    for m in (4, 6, 8, 12):
        greedy_test(m)
    random_tables()


if __name__ == "__main__":
    run()
