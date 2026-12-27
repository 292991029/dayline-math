"""Finite certificates for the exact drawdown threshold. Python 3.9+, no dependencies."""
from fractions import Fraction
from itertools import product
from math import gcd

if not __debug__:
    raise RuntimeError("Run without -O to enable the assertions.")


def dot(a, b):
    return sum(i*j for i, j in zip(a, b))


def det(a):
    if not a:
        return 1
    return sum((-1)**i * v * det([r[:i]+r[i+1:] for r in a[1:]])
               for i, v in enumerate(a[0]))


def left(a):
    return [(-1)**i * det(a[:i]+a[i+1:]) for i in range(len(a))]


def matvec(a, x):
    return tuple(dot(r, x) for r in a)


SIX = [[-300, -10, -94], [300, -10, 94], [10, 300, -695], [-10, 300, 695]]
SIX_C = [1505, 1205, -1205, 905]
SEVEN = [[-8, 1, -64, -64], [-8, -1, 64, 64], [-4, -7, -64, 64],
         [4, -7, 64, -57], [7, 4, 0, 0]]


J6 = [[-1, 1, 1], [-1, 0, 0], [1, 1, 0], [-1, -1, -1]]
J7 = [[-1, 1, 1, -1], [0, 0, 1, 1], [0, -1, -1, -1],
      [0, 1, -1, 1], [0, 0, 1, 0]]
SCALE = 1000


def adjugate(a):
    return [[(-1)**(i+j)*det([r[:i]+r[i+1:] for r in a[:j]+a[j+1:]])
             for j in range(len(a))] for i in range(len(a))]


def euclid(a, b):
    if b == 0:
        return a, 1, 0
    d, u, v = euclid(b, a % b)
    return d, v, u - (a//b)*v


def dual(matrix, coeff):
    # The signed maximal minors are a primitive, strictly positive left normal.
    k = left(matrix)
    assert min(k) > 0 and gcd(*k) == 1
    d, p = 0, []
    for v in k:
        d, a, b = euclid(d, v)
        p = [a*t for t in p] + [b]
    unimodular = [p] + list(map(list, zip(*matrix)))
    assert det(unimodular) == 1
    e = matvec(adjugate(unimodular), [0]+coeff)
    assert matvec(zip(*matrix), e) == tuple(coeff)
    return k, e


def bounds(matrix, offset, lower, upper):
    # Bound all integer parameters from a full-rank square row submatrix.
    drop = max(range(len(matrix)), key=lambda i: abs(left(matrix)[i]))
    q = matrix[:drop]+matrix[drop+1:]
    widths = [max(abs(x-b), abs(y-b)) for x, y, b in zip(lower, upper, offset)]
    del widths[drop]
    ext = [dot(map(abs, row), widths)//abs(det(q)) for row in adjugate(q)]
    return [range(-x, x+1) for x in ext]


def feasible(matrix, offset, lower, upper):
    for y in product(*bounds(matrix, offset, lower, upper)):
        q = tuple(x+b for x, b in zip(matvec(matrix, y), offset))
        if all(l <= a <= u for l, a, u in zip(lower, q, upper)):
            yield y, q


def check_unscaled():
    """Check the small unperturbed boxes directly, before choosing weights."""
    groups = {}
    points = {}
    lo = (-1210, -1530, -1210, -1210)
    hi = (1510, 1210, 1210, 1210)
    for u, t, s, r in product(range(-6, 7), range(-4, 5), range(-3, 4), range(-1, 2)):
        q = tuple(dot(row, (u, t, s)) + r*v for row, v in zip(SIX, SIX_C))
        if all(l <= x <= h for l, x, h in zip(lo, q, hi)):
            groups.setdefault((r, s), []).append(u + t)
            points[u, t, s, r] = q
    assert {k: (len(a), min(a), max(a)) for k, a in groups.items()} == {
        (-1, 3): (2, -3, -2), (-1, 0): (2, -2, -1), (0, 0): (70, -7, 6),
        (0, 1): (27, -6, 4), (0, -1): (27, -5, 5), (1, 0): (2, 0, 1)}
    for j, pair in enumerate([((4, 1), (-5, -1)), ((-5, 3), (4, -1)),
                              ((-1, -4), (1, 4)), ((1, -4), (-1, 4))]):
        for xy, side in zip(pair, (lo, hi)):
            assert [y for y, q in points.items() if q[j] == side[j]] == [(*xy, 0, 0)]
    for value, xy in [(-7, (-4, -3)), (6, (3, 3))]:
        assert [(u, t) for u, t, s, r in points if not (s or r) and u+t == value] == [xy]
    assert matvec(zip(*SIX), (30, 30, 1, 1)) == (0, 0, 0)
    assert dot(SIX_C, (30, 30, 1, 1)) == 81000
    small = {}
    for y in product(range(-12, 13), range(-12, 13), range(-1, 2), range(-1, 2)):
        q = matvec(SEVEN, y)
        if max(map(abs, q)) <= 65:
            small[y] = q
    assert len(small) == 227
    assert {y for y in small if any(y[2:])} == {
        (0, 0, 1, 0), (0, 0, -1, 0), (0, 0, 0, 1), (0, 0, 0, -1),
        (0, 1, 0, 1), (0, -1, 0, -1)}
    for j, row in enumerate(SEVEN):
        for sign in (1, -1):
            assert [y for y, q in small.items() if q[j] == sign*65] == [
                (sign*row[0], sign*row[1], 0, 0)]
    # Remove the common 2D rotation and scale. Both identities are homogeneous
    # of degree at most two in J and delta, so three J values at delta=1
    # suffice to check each polynomial (the first two columns have degree 0).
    for J in (0, 1, 65):
        a = J-1
        g = [[-8, 1, -a, -a], [-8, -1, a, a], [-4, -7, -a, a],
             [4, -7, a, 8-J], [7, 4, 0, 0]]
        b = (7*(7*J-9), 7*(7*J-25), 16*(2*J-9), 32*a, 112*(J-3))
        assert det(g[:4]) == 448*a*(J-3)
        assert matvec(zip(*g), b) == (0,)*4
        if J == 65:
            assert g == SEVEN and min(b) > 0
    print("Unscaled boxes, unique contacts and polynomial identities:", len(points), len(small))


def setup(n):
    # y=(u,t,s) in the six-stock case, (u,t,s,r) in the seven-stock case.
    if n == 6:
        g, j, coeff = SIX, J6, [1, 1, 72]
        lo, hi = [-1210, -1530, -1210, -1210], [1510, 1210, 1210, 1210]
        f, h, target, shift = 30, 7, 13, 168
    else:
        g, j = SEVEN, J7
        lo, hi = [-65]*5, [65]*5
        f, h, target, shift = 37, 9, 18, 190
        coeff = [0, 1, 2*f+h, shift+2*f-h]
    m = n-2
    matrix = [[SCALE*x+v for x, v in zip(row, a)] for row, a in zip(g, j)]
    low = [q for y, q in feasible(g, [0]*m, lo, hi) if all(x == 0 for x in y[2:])]
    assert list(map(min, zip(*low))) == lo and list(map(max, zip(*low))) == hi
    central = [matvec(matrix, y) for y, _ in feasible(g, [0]*m, lo, hi)
               if all(x == 0 for x in y[2:])]
    lower = list(map(min, zip(*central)))
    upper = list(map(max, zip(*central)))
    k, e = dual(matrix, coeff)
    ref = tuple(a+1 for a in lower)
    c = [x*SCALE for x in SIX_C] if n == 6 else list(ref)
    widths = [max(abs(a), abs(b))+abs(v) for a, b, v in zip(lower, upper, c)]
    # Any q outside the prescribed translated subspace has an integral
    # leading term of magnitude >= large. This dominates all other terms.
    large = 1+max(map(abs, e))+dot(map(abs, e), widths)+221+shift+3*f+h+10
    weights = [large*t+v for t, v in zip(k, e)]
    K = dot(weights, c)-221 if n == 6 else -dot(weights, c)-h
    assert min(weights+[K]) > shift+2
    grid = []
    for b in range(3 if n == 6 else 2):
        factor = 1-b if n == 6 else b
        offset = [a*factor for a in c]
        found = list(feasible(matrix, offset, lower, upper))
        theoretical = list(feasible(g, [a*factor for a in SIX_C], lo, hi)) if n == 6 else []
        if n == 6:
            assert {y for y, _ in found} == {y for y, _ in theoretical}
        elif b == 0:
            assert {y for y, _ in found} == {y for y, _ in feasible(g, [0]*m, lo, hi)}
        else:
            assert found == [((0, 0, 0, 0), ref)]
        for y, q in found:
            for x in range(0, 3*f+1, f):
                row = (*q, b, x)
                a = h+dot(weights, q)+(b-(n == 6))*K+x-3*f
                if 0 <= a <= shift+2:
                    grid.append((row, a))
    base = 1+max(map(abs, lower+upper))
    T = base*(sum(weights)+K+f)+(n == 6)*K+3*f-h
    return lower, upper, weights, K, f, h, target, shift, T, grid

def check(n):
    lo, hi, w, K, f, h, target, D, T, grid = setup(n)
    m, denom = n-2, T+D+1
    d = Fraction(1, denom)
    o, = [q for q, a in grid if q[-2] == (2 if n == 6 else 1)]
    c, = [q for q, a in grid if a == D+1]
    assert o[-1] == 3*f and c[-2:] == (0, f)
    vals = {q:(T+a, *(T+a+(o[j]-q[j])*w[j] for j in range(m)),
               T+a+(o[-2]-q[-2])*K, T+a+3*f-q[-1]) for q, a in grid}
    assert vals[o] == (T,)*(n+1)
    sets = [{q for q in vals if q[j] == ext[j]} for j in range(m) for ext in (lo, hi)]
    assert all(len(s) == 1 for s in sets)
    only_low = {q for q in vals if q[-1] == 0}
    assert only_low and not (set.union(*sets, only_low) & {o, c})
    # All ordered pairs, including repeated quotes. We keep peak and trough
    # roles of the same pair together, since either way two times are needed.
    active, counts, best = [set(), set(), set()], [0]*3, [Fraction(0)]*3
    legal = 0
    for x, u in vals.items():
        for y, v in vals.items():
            if (u[0]-v[0])*denom > u[0]:
                continue
            legal += 1
            for i, j in enumerate([0, -2, -1]):
                if (u[j]-v[j])*denom >= u[j]:
                    assert x != o and y != c and x != y
                    counts[i] += 1
                    active[i].update((x, y))
                else:
                    best[i] = max(best[i], Fraction(u[j]-v[j], u[j]))
    obligations = sets + [only_low] + active
    assert all(obligations)
    assert sum(map(len, obligations)) == len(set.union(*obligations))
    assert best[1] == Fraction(1, denom+o[-2]*K)
    assert best[2] == Fraction(1, denom+2*f)
    assert counts == [1, 1, 985 if n == 6 else 1]
    assert (len(vals), legal) == ((156, 12486) if n == 6 else (229, 27760))
    print(n, "stocks. Rows / ordered pairs / legal:", len(vals), len(vals)**2, legal)
    print("Qualifying pairs for A, k, i:", counts)
    print("Distinct quote counts for i-low, A-pair, k-pair, i-pair:",
          [len(s) for s in obligations[-4:]])
    peak_k, = active[1] - {o}
    rare = [q for q, a in grid if a == target]
    peak_i, = [q for q in rare if q[-1] == f]
    trough_i, = [q for q in rare if q[-1] == 3*f]
    ordinary = sorted([next(iter(z)) for z in sets], key=lambda q: vals[q][0])
    end = [min(only_low, key=lambda q: vals[q][0]), c, next(iter(active[0] - {c}))]
    for use_k, use_i in [(True, True), (True, False), (False, True)]:
        seq = ([peak_k, o] if use_k else [])+ordinary+([peak_i, trough_i] if use_i else [])+end
        path = [o]+seq+[c]
        assert list(map(min, zip(*path))) == lo+[0, 0]
        assert list(map(max, zip(*path))) == hi+[o[-2], 3*f]
        dd = [max(Fraction(vals[x][j]-vals[y][j], vals[x][j]) for a, x in enumerate(path)
                  for y in path[a:]) for j in range(n+1)]
        assert dd[0] == d and min(dd[1:-2]) >= d
        assert (dd[-2] >= d if use_k else dd[-2] == best[1])
        assert (dd[-1] >= d if use_i else dd[-1] == best[2])
        assert len(seq) == 2*n+(3 if use_k and use_i else 1)
        if not (use_k and use_i):
            padded = [o] + path
            assert max(Fraction(vals[x][0]-vals[y][0], vals[x][0]) for pos, x in enumerate(padded)
                       for y in padded[pos:]) == d
            assert len(padded)-2 == 2*n+2
            assert all(max(Fraction(vals[x][j]-vals[y][j], vals[x][j])
                           for pos, x in enumerate(padded) for y in padded[pos:]) == loss
                       for j, loss in enumerate(dd))
    print("Verified exact paths of lengths", 2*n+3, 2*n+2, 2*n+1, "(both short choices).")


if __name__ == "__main__":
    check_unscaled()
    check(6)
    check(7)
