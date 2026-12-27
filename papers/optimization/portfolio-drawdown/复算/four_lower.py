"""Exact four-coordinate lower bound. No project inputs or dependencies."""
from fractions import Fraction
from itertools import product

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

grid = list(product(range(5), *(range(0, 5, 2) for _ in range(3))))
b = 7000
o = c = (2, 2, 2, 2)
d = Fraction(11, 7011)


def values(x):
    total = b + sum(x)
    return (total,) + tuple(total - z + 2 for z in x)


def at_least(u, v):
    return (u - v) * 7011 >= 11 * u


def legal(u, v):
    return (u - v) * 7011 <= 11 * u


def verify(rows, roles):
    path = [o, *rows, c]
    assert set(path) <= set(grid)
    assert all(min(row) == 0 and max(row) == 4 for row in zip(*path))
    vals = [values(x) for x in path]
    dd = [max(1 - Fraction(v[h], u[h]) for p, u in enumerate(vals)
              for v in vals[p:]) for h in range(5)]
    assert dd[0] == d
    assert all(dd[h] >= d for h in roles)
    return [str(x) for x in dd]


def main():
    roles = [set() for _ in range(10)]
    counts = [0] * 5
    valid = 0
    for x, y in product(grid, repeat=2):
        u, v = values(x), values(y)
        if not legal(u[0], v[0]):
            continue
        valid += 1
        for h in range(5):
            if at_least(u[h], v[h]):
                counts[h] += 1
                roles[2*h].add(x)
                roles[2*h+1].add(y)
                if h == 0:
                    assert sum(x) == 11 and sum(y) == 0
                else:
                    i = h - 1
                    assert all(x[j] == 4 and y[j] == 0 for j in range(4) if j != i)
                    assert x[i] < y[i]
    assert all(roles)
    assert sum(map(len, roles)) == len(set.union(*roles))
    assert not (set.union(*roles) & {o, c})
    print("grid / pairs / legal:", len(grid), len(grid)**2, valid)
    print("qualifying pair counts (A, B1..B4):", counts)
    print("ten disjoint interior role sizes:", list(map(len, roles)))
    anchor = [(3, 0, 4, 4), (0, 0, 0, 0)]
    pairs = [[tuple(0 if i == j else 4 for j in range(4)),
              tuple(4 if i == j else 0 for j in range(4))] for i in range(4)]
    print("m=10:", verify(anchor + sum(pairs, []), range(5)))
    for i, pair in enumerate(pairs):
        print(f"m=9 B{i+1}:", verify([o] * 5 + anchor + pair, [i+1]))


if __name__ == "__main__":
    main()
