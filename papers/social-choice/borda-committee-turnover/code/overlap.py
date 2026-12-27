"""Exact partial turnover at a prescribed committee size. Python 3.10+, no -O."""
from collections import Counter
import argparse
import frontier
import fixed


def maximum(seats, h, n, d):
    """Largest possible number of changes. Require two defined cutoff gaps."""
    if min(seats, h, d) < 1 or n < seats+2:
        raise ValueError("Require seats,h,d >= 1 and n >= seats+2")
    return min(seats, n-seats-1, frontier.maximum_seats(h, n, d))


def candidates(seats, h, k, d):
    """Minimum field to change exactly k of the seats at d votes, or None."""
    if min(seats, h, d) < 1 or not 0 <= k <= seats:
        raise ValueError("Require seats,h,d >= 1 and 0 <= k <= seats")
    if k == 0:
        return seats+2
    lower = frontier.candidates(k, h, d)
    return None if lower is None else max(lower, seats+k+1)


def _boundary(k, h, d):
    n = frontier.candidates(k, h, d)
    f = n-2*k-1
    h = min(k, h)
    t = (k+h-1)//h
    if f == 0:
        return frontier.construct_exact(k, h, n, d), 0, False
    if k % h == 0:
        # This same layout is needed for the three-voter case.
        rows = fixed.construct_fixed(k, h, n, use_p=min(d-2*t, 2*t))
        return rows, 2*t, False
    return frontier.construct_exact(k, h, n, d), 2*t-2, d == 4*t


def _promote(base, k, d, s):
    """Move the first s auxiliary names to strictly above both groups."""
    rows, regular, extra = base
    f = len(rows[0])-2*k-1
    assert 0 <= s <= f
    chosen = {'F'+str(i): 'C'+str(i) for i in range(s)}
    out = []
    special = extra and s > 0
    for i, row in enumerate(rows):
        promote = i < regular
        if special and row[-2:] == ['F0', 'D']:
            assert s == f == 1 and not promote
            promote = True
            special = False
        if promote:
            row = [x for x in row if x in chosen] + [x for x in row if x not in chosen]
        out.append([chosen.get(x, x) for x in row])
    assert not special
    assert len(out) <= d and (d-len(out))%2 == 0
    for _ in range((d-len(out))//2):
        out.extend([out[0][:], out[0][::-1]])
    return out


def _extend(base, k, d, seats, n):
    n0 = len(base[0][0])
    s = min(seats-k, n0-2*k-1)
    rows = _promote(base, k, d, s)
    top = ['C'+str(i) for i in range(s, seats-k)]
    bottom = ['Z'+str(i) for i in range(n-n0-len(top))]
    assert len(top)+n0+len(bottom) == n
    return [top+row+bottom for row in rows]


def construct(seats, h, n, d, k):
    """Full ballots with k changes, or None. C stays, A leaves, B enters."""
    if k < 0 or k > maximum(seats, h, n, d):
        return None
    if not k:
        row = ['C'+str(i) for i in range(seats)]
        row += ['Z'+str(i) for i in range(n-seats-1)] + ['D']
        return [row[:] for _ in range(d)]
    return _extend(_boundary(k, h, d), k, d, seats, n)


def recount(rows, seats, h, n, d, k):
    """Independent recount with no use of the predicted scores."""
    assert len(rows) == d
    names = set(rows[0])
    assert len(names) == n and 'D' in names
    assert all(len(row) == n and set(row) == names for row in rows)
    groups = {p:{x for x in names if x.startswith(p)} for p in 'ABC'}
    assert len(groups['A']) == len(groups['B']) == k
    assert len(groups['C']) == seats-k
    winners = []
    top = []
    gaps = []
    for post, label in enumerate('AB'):
        scores = Counter()
        for row in rows:
            alive = [x for x in row if not post or x != 'D']
            scores.update({x:i for i,x in enumerate(reversed(alive))})
        assert len(scores) == n-post
        assert sum(scores.values()) == d*(n-post)*(n-post-1)//2
        assert max(Counter(scores.values()).values()) <= h
        order = sorted(scores, key=scores.get, reverse=True)
        gap = scores[order[seats-1]]-scores[order[seats]]
        assert gap > 0
        assert set(order[:seats-k]) == groups['C']
        top.append(order[:seats-k])
        assert all(scores[order[i]] > scores[order[i+1]] for i in range(seats-k))
        assert set(order[seats-k:seats]) == groups[label]
        if k:
            # The entering/leaving group also precedes all outsiders.
            assert set(order[seats:seats+k]) == groups['AB'[1-post]]
        winners.append(set(order[:seats]))
        gaps.append(gap)
    assert top[0] == top[1]
    assert len(winners[0]-winners[1]) == k
    assert 'D' not in winners[0]
    return gaps


def verify(limit, all_through):
    if not __debug__:
        raise RuntimeError('Run without -O')
    count = all_count = 0
    for k in range(1, limit+1):
        for h in range(1, k+2):
            t = (k+h-1)//h
            for d in range(2*t+1, 4*t+7):
                n0 = frontier.candidates(k, h, d)
                base = _boundary(k, h, d)
                f = n0-2*k-1
                assert len(base[0][0]) == n0
                full = k <= all_through
                if full:
                    chosen = range(f+1)
                else:
                    chosen = sorted({1, f//2, max(1,f-1), f} - {0}) if f else []
                for s in chosen:
                    seats = k+s
                    assert candidates(seats,h,k,d) == n0
                    assert maximum(seats,h,n0,d) == k
                    try:
                        recount(_promote(base,k,d,s),seats,h,n0,d,k)
                    except AssertionError as exc:
                        raise AssertionError((k,h,d,n0,s)) from exc
                    count += 1
                    all_count += int(full)
                if full:
                    for s, padding in [(f+1,0),(f+2,3),(f//2,2)]:
                        seats = k+s
                        n = max(n0, seats+k+1)+padding
                        recount(construct(seats,h,n,d,k),seats,h,n,d,k)
                        count += 1
    for seats, h, n, d in [(1,1,3,1),(4,1,6,2),(10,9,22,6),(20,1,36,7),(20,1,40,9),(20,1,41,9)]:
        for k in range(seats+1):
            rows = construct(seats,h,n,d,k)
            lower = candidates(seats,h,k,d)
            assert (rows is not None) == (lower is not None and n >= lower)
            if rows:
                recount(rows,seats,h,n,d,k)
                count += 1
    print('Partial turnover recounts:',count,'including',all_count,
          'minimum fields with every possible number of common winners through',all_through)


def exhaustive():
    """Enumerate small elections independently of the score or construction bounds.

    Rename candidates to fix the first ballot. The remaining ballots form a
    multiset. Try every possible withdrawal, not only the last-ranked name.
    """
    from itertools import permutations, combinations_with_replacement
    from math import comb, factorial
    if not __debug__:
        raise RuntimeError('Run without -O')
    count = cells = 0
    for n, largest_d in [(3,10), (4,8), (5,4), (6,3), (7,2), (8,2)]:
        first = tuple(range(n))
        ballots = list(permutations(first))  # offsets indexed by candidate
        for d in range(1, largest_d+1):
            needed = {}
            runs = 0
            for others in combinations_with_replacement(ballots, d-1):
                runs += 1
                votes = (first,)+others
                old = tuple(map(sum, zip(*votes)))
                before = sorted(first, key=old.__getitem__, reverse=True)
                cap1 = max(old.count(v) for v in old)
                cut = {i for i in range(1,n-1) if old[before[i-1]]>old[before[i]]}
                if not cut:
                    continue
                # A deleted nonwinner has lower score than some winner.
                for pos in range(min(cut),n):
                    D = before[pos]
                    left = [i for i in first if i != D]
                    new = [old[i]-sum(v[i]>v[D] for v in votes) for i in left]
                    cap = max(cap1,max(new.count(v) for v in new))
                    after = sorted(range(n-1),key=new.__getitem__,reverse=True)
                    for K in cut:
                        if K>pos or new[after[K-1]] == new[after[K]]:
                            continue
                        k = len(set(before[:K])-{left[i] for i in after[:K]})
                        needed[K,k] = min(cap,needed.get((K,k),n+1))
            assert runs == comb(factorial(n)+d-2,d-1)
            count += runs
            for K in range(1,n-1):
                for h in range(1,n+1):
                    seen = {k for k in range(K+1) if needed.get((K,k),n+1) <= h}
                    expected = set(range(maximum(K,h,n,d)+1))
                    assert seen == expected, (K,h,n,d,seen,expected)
                    cells += 1
            print('n,d,normalized profiles:',n,d,runs,flush=True)
    print('Exhaustive profiles:',count,'committee/cap comparisons:',cells)


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--exhaustive',action='store_true',help='enumerate small elections only')
    parser.add_argument('--limit',type=int,default=12)
    parser.add_argument('--all-through',type=int,default=8)
    parser.add_argument('--example',type=int,nargs=5,metavar=('SEATS','H','N','D','CHANGES'))
    args = parser.parse_args()
    if args.exhaustive:
        exhaustive()
    elif args.example:
        K,h,n,d,k = args.example
        print('Maximum changes:',maximum(K,h,n,d))
        result = construct(K,h,n,d,k)
        if result is None:
            print('No such profile')
        else:
            print('Cutoff gaps:',*recount(result,K,h,n,d,k))
            for ballot in result:
                print(*ballot)
    else:
        if not 1 <= args.all_through <= args.limit:
            parser.error('Require 1 <= all-through <= limit')
        verify(args.limit,args.all_through)
