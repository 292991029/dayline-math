"""Integer checks for the four-stock drawdown-cap example. Only the standard library is needed."""
from fractions import Fraction
from itertools import product
from collections import Counter

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

w = (11476, 10930, 12460, 1)
h = (22, 27, 25)
T = 500 * sum(w)
D = T + 121
d = Fraction(20, D)
o, c = (0, 0, 0, 40), (15, -26, 9, 2)


def v(q):
    return sum(a*b for a, b in zip(w[:3], q[:3]))


def values(t):
    a = T + v(t) + t[3]
    return (a, *(a - wi*ti for wi, ti in zip(w[:3], t[:3])), a - t[3] + 40)


def verify(seq, expected):
    path = [o] + seq + [c]
    assert all(t in rows for t in path)
    assert [(min(t), max(t)) for t in zip(*path)] == [(-x, x) for x in h] + [(0, 40)]
    vals = list(map(values, path))
    dd = [max(Fraction(u[i]-t[i], u[i]) for a, u in enumerate(vals) for t in vals[a:])
          for i in range(5)]
    assert dd[0] <= d and all(dd[i] >= d for i in expected)
    print(len(seq), [str(x) for x in dd])
    return min(dd)


assert T == 17433500 and values(o)[0] == T + 40 and values(c)[0] == T + 102
lo = (values(o)[0]*(D-20) + D-1)//D - T
hi = values(c)[0]*D//(D-20) - T
assert (lo, hi) == (21, 122)
Q = {q: v(q) for q in product(*(range(-x, x+1) for x in h)) if lo - 40 <= v(q) <= hi}
# Compare the 45 congruence cases in the proof with the full three-column grid.
reduced = {}
for q1 in range(-22, 23):
    z = q1 % 2
    t = (z-105*q1)//2
    for q3 in range((-7*t+25) % 50 - 25, 26, 50):
        q2 = (t-57*q3)//50
        if abs(q2) <= 27:
            reduced[q1, q2, q3] = (1093*z-5*q1-2*q3)//10
assert reduced == Q
# Independent parametrization, obtained by solving the two linear congruences.
alt = {}
for z in (0, 1):
    for t in range(-5+z, 6):
        for s in range(-2, 3):
            point = (6*t+3*z+20*s, -12*t-2*z-21*s, 5*t-z)
            if all(abs(a) <= b for a, b in zip(point, h)):
                alt[point] = 108*z-4*t-10*s
assert alt == Q
assert sorted(Counter(Q.values()).items()) == list(zip(
    [*range(-10, 11, 2), *range(100, 119, 2)],
    [1, 2, 2, 2, 2, 3, 2, 2, 2, 2, 1, 1, 1, 2, 2, 2, 2, 2, 2, 2, 1]))
rows = {q+(x,): values(q+(x,)) for q, z in Q.items()
        for x in range(max(0, lo-z), min(40, hi-z)+1)}
assert sum(z < 50 for z in Q.values()) == 21 and len(Q) == 38
faces = [[q for q in Q if q[j] == sign*h[j]] for j in range(3) for sign in [-1, 1]]
assert all(len(f) == 1 for f in faces)
extrema = [f[0] for f in faces]
print("Six faces:", extrema)
roles = [{t for t in rows if t[:3] == q} for q in extrema] + [{t for t in rows if t[3] == 0}]
roles += [set() for _ in range(4)]
legal, counts = 0, [0, 0]
# Strictly exceeding the proposed G_10 must force the same four peak/trough roles.
next_best = Fraction(20, T+122)
assert Fraction(19, T+21) < next_best < d < Fraction(21, T+122)
for x, u in rows.items():
    for y, t in rows.items():
        if (u[0]-t[0])*D > 20*u[0]:
            continue
        legal += 1
        for j, i in enumerate((0, 4)):
            delta = u[i]-t[i]
            assert (delta*(T+122) > 20*u[i]) == (delta*D >= 20*u[i])
            if delta*D >= 20*u[i]:
                counts[j] += 1
                roles[7+2*j].add(x)
                roles[8+2*j].add(y)
assert (len(rows), legal, counts) == (651, 322618, [17, 245])
assert list(map(len, roles)) == [28,12,14,26,20,20,17,17,1,29,10]
assert all(roles) and sum(map(len, roles)) == len(set.union(*roles))
assert not {o, c} & set.union(*roles)
assert {rows[t][0]-T for t in roles[7]} == {121} and {rows[t][0]-T for t in roles[8]} == {101}
assert {v(t) for t in roles[9]} == {10} and {v(t) for t in roles[10]} == {-10}
print("Rows, pairs, legal, qualifying (A and B4):", len(rows), len(rows)**2, legal, counts)
print("Eleven disjoint interior role sizes:", list(map(len, roles)))
low = [q+(30-v(q),) for q in extrema]
pair_b = [(-20, 21, 0, 20), (20, -21, 0, 40)]
upper = [(15, -26, 9, 0)]
pair_a = [(15, -26, 9, 21), (15, -26, 9, 1)]
assert verify(low + pair_b + upper + pair_a, range(5)) == d
verify(low + upper + pair_a, range(4))
verify(low + pair_b + upper, range(1,5))
verify([o] + low + upper + pair_a, range(4))
verify([o] + low + pair_b + upper, range(1, 5))
assert verify(low + pair_b + upper + [(15, -26, 9, 22)], range(1, 5)) == Fraction(20, T+122)
