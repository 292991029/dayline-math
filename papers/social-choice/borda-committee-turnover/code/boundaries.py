"""Adversarial recounts for the punctured-interval lemma and winner promotion.

Python >=3.10, standard library only, run without -O. The audit treats
sharp.paired_jumps and overlap.construct as systems under test. Its own
parameter search, residue paths, scoring and analytical margins do not
call any helper in the construction package.
"""
from collections import Counter
from fractions import Fraction
from itertools import combinations, count, permutations
from math import gcd

if not __debug__:
    raise RuntimeError("Assertions must be enabled")


def check_map(m, w, a, X, Y, match):
    """Check the two intervals first, then pair each positive jump greedily."""
    assert set(match) == X and len(X) == len(Y) == w
    assert set(match.values()) == Y
    steps = Counter(y - x for x, y in match.items())
    assert set(steps) <= set(range(m + 1)) and sum(steps.values()) == w
    assert sum(i * v for i, v in steps.items()) == m * a
    for i in range(1, m // 2):
        assert steps[i] == steps[m - i]
    assert not steps[m // 2] % 2
    assert steps[0] - steps[m] == w - 2 * a
    assert sum(steps[i] for i in range(m // 2 + 1, m + 1)) + steps[m // 2] // 2 == a


def variants(m, w, a, B, H, C, W, X, Y, case, all_choices):
    """Choose orbits by gcd classes. Generate paths from their internal vertices.

    The order and optional labels differ from the generator. For small m
    enumerate every admissible choice of cycles and free labels, including
    the empty labelling. Each retained edge is checked against both sets.
    """
    g = gcd(m, W)
    P = m // g
    b = B % P
    partial = {(C + j * W) % m for j in range(b)}
    assert (C + b * W - H) % m == 0
    avoid = case in (1, 2) or (case == 3 and w % 2 == 0)
    must = {C % g} if case == 4 else set()
    available = set(range(g)) - ({C % g} if avoid else set()) - must
    total = 0
    for choice in combinations(sorted(available, reverse=True), B // P - len(must)):
        starts = partial | {v for v in range(m) if v % g in must | set(choice)}
        assert len(starts) == B
        free = sorted(starts - set(range(B)))
        labels = sorted(set(range(B)) - starts, reverse=True)
        for order in permutations(labels):
            label = {v: v for v in starts if v < B} | dict(zip(free, order))
            lo = label.copy()
            hi = {(q + W) % m: W + j for q, j in label.items()}
            if case in (1, 2):
                assert H % m not in lo and C % m not in hi
                lo[H % m] = H
                hi[C % m] = C
            assert lo.keys() == hi.keys()
            edges, used, removed = {}, set(), []
            for q, start in lo.items():
                end = hi[q]
                assert start <= end
                interior = [z for z in range(q, end, m) if start < z]
                assert all(B <= z < W for z in interior)
                path = [start, *interior, end]
                if case == 4 and q == C % m:
                    assert C in path and H in path
                for x, y in zip(path, path[1:]):
                    if x == y:
                        continue
                    if case == 4 and q == C % m and C <= x < H:
                        assert y - x == m
                        removed.append((x, y))
                        continue
                    assert x in X and y in Y and x not in edges and y not in used
                    edges[x] = y
                    used.add(y)
            assert len(removed) == ((H - C) // m if case == 4 else 0)
            assert X - edges.keys() == Y - used
            check_map(m, w, a, X, Y, {x: edges.get(x, x) for x in X})
            total += 1
            if not all_choices:
                return total
    assert total
    return total


def jumps(limit=72, all_through=12):
    """Include both parity choices, endpoint equalities and 2a=w as a stress test."""
    from sharp import paired_jumps

    selected, alternatives, special = Counter(), Counter(), Counter()
    for m in range(2, limit + 1, 2):
        for w in range(m + 2, 3 * m + 2):
            W = w + (w % 2 == 0)
            for B in range(1 + min(m // 2, W - m)):
                C = w // 2 if w % 2 == 0 else w + B
                X = set(range(W)) - {C}
                for ell in range(w):
                    H = w + B - ell
                    a, rem = divmod(B * W + C - H, m)
                    if rem or a < 0 or 2 * a > w:
                        continue
                    Y = set(range(B, B + w + 1)) - {H}
                    case = 1 if B % (m // gcd(m, W)) else 2 if H < C else 3 if H == C else 4
                    args = m, w, a, B, H, C, W, X, Y, case
                    try:
                        match = paired_jumps(w, m, B, ell)
                        check_map(m, w, a, X, Y, match)
                        alternatives[case] += variants(*args, m <= all_through)
                    except AssertionError as exc:
                        raise AssertionError((m, w, a, B, ell, H, C, case)) from exc
                    selected[case] += 1
                    special['upper cancellation'] += H >= W and case == 4
                    special['shared internal hole'] += case == 3 and w % 2 == 0
                    special['2a=w'] += 2 * a == w
                    special['interior cut'] += case == 4 and H < W
                    if (m, w, B, ell) == (14, 34, 6, 9):
                        assert (W, C, H, a, case) == (35, 17, 31, 14, 4)
                        assert match[3] == 17 and match[31] == 37 and 17 not in match
                        assert match[2] == 10 and 31 not in match.values()
    assert set(selected) == set(range(1, 5)) and all(special.values())
    print('Interval configurations by branch:', sorted(selected.items()), sum(selected.values()))
    print('Independent orbit/label choices:', sorted(alternatives.items()), sum(alternatives.values()))
    print('Overlapping stress subsets:', dict(special), flush=True)


def field(k, h, d):
    """Scan f from zero using distances from each cutoff, without inverse formulas."""
    t = (k + h - 1) // h
    p = d - 2 * t
    m = t * (k - (t - 1) * h)
    mu_k = k + 2 * sum(i // h for i in range(k))
    assert p >= 1
    for f in count():
        n = 2 * k + 1 + f
        if p == 1 and 2 * ((n - 1) // 2) < d * m + t:
            continue
        slack = k * d * (n - k - 1) - (2 * n - 1) * mu_k
        need = 0 if d * n % 2 else k * n if f == 0 else k
        if slack >= need:
            return f


def tally(ballots, names, post):
    scores = dict.fromkeys(names, 0)
    if post:
        del scores['D']
    for row in ballots:
        assert set(row) == names and len(row) == len(names)
        rank = 0
        for x in reversed(row):
            if post and x == 'D':
                continue
            scores[x] += rank
            rank += 1
    assert sum(scores.values()) * 2 == len(ballots) * len(scores) * (len(scores) - 1)
    return scores


def promotion(k, h, t, requested_p, f, hist):
    from overlap import construct

    w = k - t * (k - (t - 1) * h)
    a = 2 * t - 2 * bool(w)
    p = 2 * t if not w and requested_p == 2 * t + 2 else requested_p
    n, d = 2 * k + 1 + f, 2 * t + p
    u = int(w != 0 and p == 2 * t)
    q = min(p, (d - 3) // 2) if w else p
    assert 1 <= f and 0 <= q <= a
    base = construct(k, h, n, d, k)
    assert len(base) == d and len(base[0]) == n
    A, B = ({g + str(i) for i in range(k)} for g in 'AB')
    F = ['F' + str(i) for i in range(f)]
    names = A | B | set(F) | {'D'}
    raw = [tally(base, names, post) for post in (False, True)]
    # On each E ballot, directly count A and B below each auxiliary.
    weights = {x: 0 for x in F}
    for row in base[-p:]:
        below = 0
        for x in reversed(row):
            if x in A or x in B:
                below += 1
            elif x != 'D':
                weights[x] += below
    H, rem = divmod(sum(weights.values()), k)
    assert rem == 0
    if w and p in (a, a + 1):
        assert q == p - 1
        if f == 1:
            assert H >= 1 + p % 2
        else:
            assert H >= p * (f - 1) + 1
            N = (2 * t - p) * k * k + t * k - (4 * k + 1) * w
            c = (H * k - N) // 2
            if t == 2 and c > 0:
                assert c < k - 1
                hist['t=2 case II fields with f>=2'] += 1
            if (k, h, p) == (3, 2, 2):
                assert N == 11 and H == 3 and f == 2 and c < 0
                hist['exception (3,2,2)'] += 1
    for s in range(1, f + 1):
        rows = construct(k + s, h, n, 2 * t + requested_p, k)
        assert len(rows) == 2 * t + requested_p
        if p != requested_p:
            assert rows[-1] == rows[-2][::-1]
        # Remove any final reverse pair before comparing the raw score changes.
        rows = rows[:d]
        C = ['C' + str(i) for i in range(s)]
        labels = (names - set(F[:s])) | set(C)
        margins = []
        for post, winners in enumerate((A, B)):
            scores = tally(rows, labels, post)
            assert max(Counter(scores.values()).values()) <= h
            order = sorted(scores, key=scores.__getitem__, reverse=True)
            assert order[:s] == C and set(order[s:s + k]) == winners
            assert all(scores[order[j]] > scores[order[j + 1]] for j in [*range(s), s + k - 1])
            for x, score in scores.items():
                old = 'F' + x[1:] if x in C else x
                if x in C:
                    diff = a * (2 * k + 1 - post) + q * (f - s) + 2 * k * u
                elif x in A or x in B:
                    diff = -a * s - u
                elif x == 'D':
                    diff = -a * s
                else:
                    diff = -q * s
                assert score == raw[post][old] + diff
            margins.append(scores[C[-1]] - scores[order[s]])
        before, G = margins
        assert before == G + t - bool(w) and G > 0
        if w:
            expected2 = (2 * ((a - p + 2 * u) * k + weights[F[s - 1]])
                         + H - p - 1 - 2 * (p - q) * (s - 1) + 2 * u * s)
            key = 'p=a' if p == a else 'p=a+1' if p == a + 1 else 'p=a+2' if p == a + 2 else 'p<a'
            if t == 2 and p in (a, a + 1):
                hist['t=2 at a or a+1'] += 1
            if p == a + 2:
                assert f == s == H == 1 and G == k - t + 1
        else:
            eta = (p * (k - 1) - t + 1) % 2
            expected2 = 3 * (2 * t - p) * k + t - p + 1 + eta + 2 * weights[F[s - 1]]
            key = 'divisible reverse pair' if p != requested_p else 'divisible direct'
        assert 2 * G == expected2
        hist[key] += 1
        hist['total'] += 1


def promotions(limit=36):
    hist = Counter()
    for k in range(1, limit + 1):
        for h in range(1, k + 2):
            t = (k + h - 1) // h
            w = k - t * (k - (t - 1) * h)
            a = 2 * t - 2
            hot = (a - 1, a, a + 1, a + 2) if w else (2 * t - 1, 2 * t, 2 * t + 2)
            for p in hot:
                f = field(k, h, 2 * t + p)
                if not f:
                    hist['f=0 skipped fields'] += 1
                    continue
                try:
                    promotion(k, h, t, p, f, hist)
                except AssertionError as exc:
                    raise AssertionError((k, h, t, p, f)) from exc
    assert hist['exception (3,2,2)'] == 1
    print('Promotions (t=2 and field counts overlap other groups):', dict(hist))


def examples():
    from overlap import construct

    rows = construct(10, 9, 21, 5, 10)
    M0 = sum(sum(x.startswith('A') for x in row[row.index('D') + 1:]) +
             sum(x.startswith('B') for x in row[:row.index('D')]) for row in rows)
    assert M0 == 26 and 10 * M0 % 10 == 0 and M0 % 10 == 6
    assert field(7, 6, 5) == 2 and field(10, 9, 6) == 1
    assert [field(10, 9, d) for d in range(5, 9)] == [0, 1, 0, 0]
    assert Fraction(5 * 15, 4 * (1 + 2 * Fraction(5, 7))) - Fraction(29, 4) == Fraction(8, 17)
    for a in range(3, 100):
        k, w = 72 * a + 12, 60 * a
        N = (2 * a + 1) * k**2 + (a + 1) * k - (4 * k + 1) * w
        Q = Fraction(N, k + 2 * w)
        assert Q == 54 * a**2 - 48 * a - Fraction(11, 8) + Fraction(345, 2 * (192 * a + 12))
        f0 = 54 * a**2 - 48 * a - 1
        assert (k + 2 * w) * f0 - N == k - 180
        if a == 3:
            assert Q == Fraction(16705, 49) and f0 == 341
    print('Cross-count, parity gap and both arithmetic examples verified.', flush=True)


if __name__ == '__main__':
    examples()
    jumps()
    promotions()
