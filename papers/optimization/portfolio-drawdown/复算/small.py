"""Independent integer checks for the three-stock examples and small parameter boxes."""
from fractions import Fraction
from itertools import product

if not __debug__:
    raise RuntimeError("保留断言")


def role_check():
    rows = list(product(range(21), range(21), range(0, 21, 2)))
    assert len(rows) == 4851
    v = [(800+sum(p),) + tuple(812+sum(p)-x for x in p) for p in rows]
    tasks = []
    for j in range(4):
        projected = {(x[0], x[j]) for x in v}
        peaks, valleys = set(), set()
        for a, u in projected:
            for b, z in projected:
                if b*839 >= 800*a and z*839 <= 800*u:
                    peaks.add((a, u))
                    valleys.add((b, z))
        tasks += [{p for p, x in zip(rows, v) if (x[0], x[j]) in group}
                  for group in (peaks, valleys)]
    assert all(tasks)
    assert sum(map(len, tasks)) == len(set.union(*tasks))
    assert (12,)*3 not in set.union(*tasks)
    print("Three stocks, distinct roles", len(rows), list(map(len, tasks)))


def two_observations():
    """All eight orders of the two inner extrema in the introductory example."""
    w, W, o = (1,)*3, (4,)*3, (2,)*3
    def losses(trail):
        v = [(24+sum(x),) + tuple(26+sum(x)-t for t in x) for x in trail]
        return tuple(max(Fraction(p-q, p) for i,p in enumerate(x) for q in x[i:])
                     for x in zip(*v))
    all_values = [losses([o, row, tuple(h-t for h,t in zip(W,row)), o])
                  for row in product(*[(0,h) for h in W])]
    assert [all_values[j][0] for j in [0,1,3,7]] == [
        Fraction(1,5), Fraction(1,15), Fraction(1,8), Fraction(1,3)]
    paths = [x for x in all_values if x[0] == Fraction(1,8)]
    assert len(paths) == 3
    assert all(sorted(x[1:]) == [0, 0, Fraction(4,17)] for x in paths)
    assert min(map(max,zip(*paths))) == Fraction(1,8) and max(map(min, paths)) == 0
    print("Two observations: 8 orders, 3 compatible, F = 1/8 and G = 0")


def crossing_example():
    """Direct all-pairs calculation and independent three-row minimum."""
    w, W = (6,35,53), (12,210,212)
    o, c = (6,35,159), (0,105,106)
    d, target = Fraction(1,4806), Fraction(1,4809)
    A = lambda x: 9400 + sum(x)
    V = lambda x: (A(x),) + tuple(A(x)+p-t for p,t in zip(o,x))
    rows = [x for x in product(*(range(0,h+1,g) for h,g in zip(W,w)))
            if (1-d)*A(o)<=A(x) and (1-d)*A(x)<=A(c)]
    assert len(rows)==7
    pairs = [(x,y) for x,y in product(rows,repeat=2) if (1-d)*A(x) <= A(y)]
    def pair_loss(x,y,j):
        return 1-Fraction(V(y)[j],V(x)[j])
    caps = tuple(max(pair_loss(x,y,j) for x,y in pairs) for j in range(4))
    assert caps == (d, target, Fraction(212,9647), Fraction(210,9769))
    def cost(x,y,i):
        seen = {z[i] for z in (o,x,y,c)}
        return (x!=o)+(y!=c)+(0 not in seen)+(W[i] not in seen)
    fees = tuple(min(cost(x,y,i) for x,y in pairs if pair_loss(x,y,i+1)>=target)
                 for i in range(3))
    assert fees == (3,2,2)
    X, Y, H = (0,0,212), (0,210,0), (12,35,159)
    assert [(x,y) for x,y in pairs if pair_loss(x,y,1)>=target] == [(X,Y)]
    assert max((x for x in rows if x[0]==W[0]), key=A) == H
    assert c[1] >= o[1] and A(H)-H[1] < (1-d)*A(o)
    assert w[2] > A(c)/(1-d)-(1-d)*A(o) and o[2] < W[2]
    def works(path):
        trail = (o, *path, c)
        if any(min(col)!=0 or max(col)!=hi for col,hi in zip(zip(*trail),W)):
            return False
        ds = [max(pair_loss(x,y,j) for i,x in enumerate(trail) for y in trail[i:])
              for j in range(4)]
        return ds[0] == d and min(ds) == target
    assert not any(works(path) for length in range(3) for path in product(rows, repeat=length))
    assert works((H,X,Y))
    print("Crossing extrema: 7 rows, 49 ordered pairs tested, fees",fees,
          "target",target,"minimum 3")



def bfs(c0):
    """Search by temporal order. No merge lemma or column-wise fee rule."""
    w, W = (8, 35, 36), (24, 140, 144)
    b, d = 7900, Fraction(1, 2011)
    o, c = (16, 70, 36), (c0, 35, 108)
    A = lambda x: b + sum(x)
    V = lambda x: (A(x),) + tuple(A(x)+u-v for u,v in zip(o,x))
    rows = [x for x in product(*(range(0, h+1, u) for u,h in zip(w,W)))
            if (1-d)*A(o) <= A(x) and (1-d)*A(x) <= A(c)]
    pairs = [(V(x), V(y)) for x in rows for y in rows if (1-d)*A(x) <= A(y)]
    target = min(max(1-Fraction(y[j], x[j]) for x,y in pairs) for j in range(4))
    assert max(1-Fraction(y[0], x[0]) for x,y in pairs) == d
    def extend(state, p):
        peaks, seen = state
        x = V(p)
        if (1-d)*peaks[0] > x[0]:
            return None
        for j in range(4):
            if x[j] <= (1-(target if j else d))*peaks[j]:
                seen |= 1 << j
        for j in range(3):
            if p[j] == 0:
                seen |= 1 << (4 + 2*j)
            if p[j] == W[j]:
                seen |= 1 << (5 + 2*j)
        return tuple(map(max, peaks, x)), seen
    states = {extend((V(o), 0), o)}
    for length in range(9):
        if any(s and s[1] == 1023 for s in (extend(state, c) for state in states)):
            print("Independent breadth-first check", c0, "target", target, "minimum", length)
            assert length == 3
            return
        states = {extend(s, p) for s in states for p in rows} - {None}
    raise AssertionError('no simultaneous witness')


def boxes():
    """Check the unperturbed inequalities and all the gaps in the small cases."""
    for b, v, last, a in [
        ((1,1,1,2), [(1,-1,-1,1),(-1,1,-1,1),(-1,0,-1,2),(0,1,1,-2)],
         (-1,-1,1,1), (-1,-1,0,2)),
        ((1,)*5, [(1,-1,-1,0,1),(-1,1,-1,0,1),(-1,-1,1,0,1),
                  (-1,0,1,-1,1), (-1,0,1,1,-1)], (0,-1,-1,1,1), (-1,-1,0,1,1))]:
        k = len(b)
        S = range(k)
        dot = lambda x,y: sum(t*u for t,u in zip(x,y))
        normal = lambda x: tuple(2*x[j]//b[j] for j in S)
        signs = (1,)*(k-2)+(-1,-1)
        ts = [x for x in product(*(range(-j,j+1) for j in b)) if sum(x)%sum(b)==0]
        cols = [tuple(100*signs[i]*(i==j)+normal(v[i])[j] for j in S) for i in S]
        cols += [tuple(-sum(x) for x in zip(*cols)), normal(a)]
        assert dot(normal(a),b)==0 and dot(normal(a),a)==8
        maxima, margins = [], []
        for g, p in zip(cols, v+[last, a]):
            others = [dot(g, x) for x in ts if x!=p]
            gap = dot(g, p) - max(others)
            assert gap>0 and sum(p)==0
            maxima.append(dot(g,p))
            margins.append(gap)
        print("Small parameter box, n", k+2, "points",len(ts),"maxima",maxima,"gaps",margins)


if __name__ == "__main__":
    two_observations()
    crossing_example()
    role_check()
    for c in (0, 8):
        bfs(c)
    boxes()
