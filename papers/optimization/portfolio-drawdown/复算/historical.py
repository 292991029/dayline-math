"""Compare two greedy procedures with/without logical reduction.

Default: recompute from anonymous candidate-by-pair data only.
--source FILE: rebuild the same data from the frozen archive, then independently
recheck values and winner sets using actual selected rows; price data are never written.
--legacy DIR: also compare every reduced family and daily optimum with the old study.
"""
import argparse
import gzip
import json
from collections import Counter
from fractions import Fraction
from itertools import combinations, product
from pathlib import Path

from quotes import actions, amounts, greedy

if not __debug__:
    raise RuntimeError("请保留断言")
ROOT = Path(__file__).resolve().parent
EDGES = tuple(combinations(range(48), 2))
INDEX = {edge: i for i, edge in enumerate(EDGES)}
END = {0, 47}
FREE = 1 << INDEX[(0, 47)]
GROUP = ('unequal', 'two_lots')
TARGET = ('min_value', 'min_value_and_set')
DATA = ROOT / 'coverage.json.gz'


def bits(mask):
    while mask:
        x = mask & -mask
        yield x.bit_length() - 1
        mask -= x


def scan(v, keep):
    """Historical running maximum, first maximum and first strict improvement."""
    peak = -1
    num, den, best = 0, 1, -1
    for j in sorted(keep):
        if v[j] > peak:
            peak, pos = v[j], j
        if den * (peak - v[j]) > num * peak:
            num, den = peak - v[j], peak
            best = INDEX[pos, j]
    return Fraction(num, den), best


def signatures(rows, equal):
    w = tuple(2 if equal else max(2, 10000 // p) for p in rows[0])
    vs = [amounts(rows, w, k) for k in actions(w, 1)]
    assert len(vs) == 1 + sum(w) and 4 <= len(w) <= 20 and len(rows) == 48
    ds, pair = zip(*(scan(v, range(48)) for v in vs))
    M = min(ds)
    raw = []
    for v, d, best in zip(vs, ds, pair):
        ge = gt = 0
        assert (best == -1) == (d == 0)
        # Direct double loop. The checks of extrema use no running maximum.
        for t, (i, j) in enumerate(EDGES):
            diff = v[i] - v[j]
            assert diff * d.denominator <= d.numerator * v[i]
            u = diff * M.denominator - M.numerator * v[i]
            if u >= 0 and M:
                ge |= 1 << t
            if u > 0:
                gt |= 1 << t
        if d:
            i, j = EDGES[best]
            assert Fraction(v[i] - v[j], v[i]) == d
        assert bool(gt) == (d > M)
        # Zero masks denote a requirement satisfied for free, including M=0.
        tie = gt if d > M else ge
        raw.append((best, format(ge, 'x'), format(tie, 'x')))
    return raw, (vs, ds)


def minimize(family):
    """Remove redundant candidates, retaining exactly the minimal nonfree masks."""
    mini = []
    for e in sorted(set(family), key=lambda v: (v.bit_count(), v)):
        if e and not e & FREE and not any(m & e == m for m in mini):
            mini.append(e)
    assert all(not e or e & FREE or any(m & e == m for m in mini) for e in family)
    return mini


def shortest(mini):
    """Enumerate one pair per essential requirement, counting the endpoint union."""
    best = set(range(48))
    for picks in product(*(list(bits(e)) for e in mini)):
        kept = END.union(*(EDGES[j] for j in picks))
        if len(kept) < len(best):
            best = kept
    return best


def by_pair(masks):
    """Keep every occurrence, including duplicates. No reduction before scoring."""
    cover = {}
    need = set()
    for a, e in enumerate(masks):
        if not e:
            continue
        need.add(a)
        for t in bits(e):
            cover.setdefault(EDGES[t], set()).add(a)
    return dict(sorted(cover.items())), need


def independently_check(masks, weighted, proposal):
    # Independent greedy using counts of candidate memberships, not set intersections.
    kept = set(END)
    while True:
        free = sum(1 << INDEX[e] for e in combinations(sorted(kept), 2))
        pending = [e for e in masks if e and not e & free]
        if not pending:
            break
        freq = Counter(t for mask in pending for t in bits(mask))
        def key(t):
            r = len(set(EDGES[t]) - kept) if weighted else 1
            return -Fraction(freq[t], r), t
        kept.update(EDGES[min(freq, key=key)])
    assert kept == proposal


def check_prices(source, kept, ties):
    vs, ds = source
    losses = [scan(v, kept)[0] for v in vs]
    assert min(losses) == min(ds)
    if ties:
        assert [i for i, x in enumerate(losses) if x == min(ds)] == [
            i for i, d in enumerate(ds) if d == min(ds)]


def trial(raw, ties, source, legacy):
    masks = [int(v[1 + ties], 16) for v in raw]
    assert all(0 <= e < 1 << len(EDGES) for e in masks)
    peaks = set(END)
    for (peak, _, _), e in zip(raw, masks):
        assert -1 <= peak < len(EDGES)
        if peak != -1:
            peaks.update(EDGES[peak])
        assert not e or (peak != -1 and (e >> peak) & 1)
    mini = minimize(masks)
    optimal = shortest(mini)
    if legacy:
        assert sorted(mini) == sorted(sum(1 << INDEX[tuple(x)] for x in member)
                                      for member in legacy["edges"])
        assert len(optimal) == legacy["length"] == len(legacy["rows"])
    choices = [optimal, peaks]
    active = [mask for mask in masks if mask and not mask & FREE]
    distinct = sorted(set(active))
    stages = [len(masks)-len(active), len(active)-len(distinct), len(distinct)-len(mini), len(mini)]
    # Repeating or deleting supersets only affects intermediate scores.
    for family in (masks, mini, distinct):
        covers, need = by_pair(family)
        for weighted in (False, True):
            kept = greedy(covers, need, 47, weighted)
            independently_check(family, weighted, kept)
            choices.append(kept)
    for kept in choices:
        free = sum(1 << INDEX[e] for e in combinations(sorted(kept), 2))
        assert END <= kept and len(kept) >= len(optimal)
        assert all(not e or e & free for e in masks)
        if source:
            check_prices(source, kept, ties or kept == peaks)
    return ([len(x)-2 for x in choices[:6]], len(mini),
            [choices[2+i] != choices[4+i] for i in range(2)],
            stages + [len(x)-2 for x in choices[6:]])


def compare(pack, sources=None, legacy=None):
    report = {}
    second_step = []
    for key in GROUP:
        days = pack[key]
        assert len(days) == 80
        total = sum(map(len, days))
        assert total == (12277 if key == GROUP[0] else 1748)
        for h, goal in enumerate(TARGET):
            outcomes = [trial(day, h, sources[key][d] if sources else None,
                              legacy[key][d][h] if legacy else None)
                        for d, day in enumerate(days)]
            sizes, minimal, changed, stages = zip(*outcomes)
            staged = list(map(sum, zip(*stages)))
            assert sum(staged[:4]) == total and staged[3] == sum(minimal)
            sums = list(map(sum, zip(*sizes)))
            hits = [sum(v[j] == v[0] for v in sizes) for j in range(2, 6)]
            compared = [[sum(v[2+i] < v[4+i] for v in sizes),
                         sum(v[2+i] == v[4+i] for v in sizes),
                         sum(v[2+i] > v[4+i] for v in sizes)] for i in range(2)]
            out = dict(candidates=total, reduced=sum(minimal), rows=sums,
                       shortest=hits, pairwise=compared, changed=list(map(sum, zip(*changed))))
            report[key+' '+goal] = out
            print(key, goal, out)
            print('Free, duplicate, strict superset, essential, distinct-only plain/weighted:', staged)
            assert staged == [
                [779,8390,2985,123,194,195], [778,8393,2983,123,195,196],
                [332,341,948,127,200,205], [329,341,951,127,200,205]
            ][2*GROUP.index(key)+h]
            second_step.append((sums[4]-staged[4], sums[5]-staged[5]))
    assert [a for a,b in second_step] == [2,2,-2,-2]
    assert sum(b for a,b in second_step) == -22
    print('Reduced minus distinct-only rows, ordinary/weighted:', second_step)
    return report


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('--source', type=Path)
    p.add_argument('--legacy', type=Path)
    p.add_argument('--export', action='store_true',
                   help='regenerate anonymised row masks, only with --source')
    args = p.parse_args()
    pack, sources, old = {}, None, None
    if args.source:
        from screen import data
        tables, counts = data(args.source)
        assert len(tables)==80 and sum(len(rows[0]) for rows in tables.values())==834
        print("Verified archive, accepted asset-days", counts["passed"]-counts["ex_on_passed"])
        sources = {}
        for i, key in enumerate(GROUP):
            pack[key], sources[key] = zip(*(signatures(rows, bool(i)) for rows in tables.values()))
        if args.legacy:
            old = json.loads((args.legacy / 'row_requirements.json').read_text('utf-8-sig'))
        report = compare(pack, sources, old)
        # Strip dates, permute days and candidates canonically, keep duplicates.
        anon = {k: sorted(sorted(row) for row in days) for k, days in pack.items()}
        encoded = json.dumps(anon, separators=(',', ':')).encode('ascii')
        if args.export:
            DATA.write_bytes(gzip.compress(encoded, mtime=0))
        assert encoded == gzip.decompress(DATA.read_bytes())
        if args.legacy:
            ref = json.loads((args.legacy / 'aggregate.json').read_text('utf-8-sig'))
            for key in GROUP:
                for goal in TARGET:
                    vals = report[key+' '+goal]['rows']
                    for i, metric in enumerate((goal, "all_action_pairs")):
                        assert vals[i]+160 == ref[key]['proposals'][metric]['rows_total']
            print("Verified all 320 reduced families, lengths and pooled peak counts.")
    else:
        if args.legacy or args.export:
            p.error('--legacy and --export require --source')
        pack = json.loads(gzip.decompress(DATA.read_bytes()))
        report = compare(pack)
    expected = ROOT/'comparison.json'
    if args.export:
        expected.write_text(json.dumps(report, ensure_ascii=False, indent=2)+'\n', encoding='utf8')
    assert report == json.loads(expected.read_text('utf8'))
    print('OK: 320 instances. Rows: optimum, peaks, raw ordinary/weighted, reduced ordinary/weighted.')
    print('Shortest: raw ordinary/weighted, reduced ordinary/weighted. Pairwise: raw <, =, > reduced.')


if __name__ == '__main__':
    main()
