"""Rounded means in Table 1. Exhaust all aggregate asks by integer partitions."""
from collections import Counter
from itertools import product
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parent))
from by_rank import cross, replay
from support import Snapshot, moment_bounds, support


def partitions(n, cap):
    """All weakly decreasing lists of positive offsets summing to n."""
    if not n:
        yield ()
    else:
        for top in range(min(n, cap), 0, -1):
            for tail in partitions(n-top, top):
                yield (top,) + tail


def audit():
    if not __debug__:
        raise RuntimeError("Run without -O")
    U = moment_bounds(20, "10.0010", "0.00005", "10.00")
    V = moment_bounds(2099, "10.0000", "0.00005", "10.00")
    assert U == (2, 2) and V == (-10, 10)
    s = Snapshot(100, 100, 100, 2000, 99, 2000, 2099, U, V)
    bids = sorted(tuple(sorted((t + (0,)*(20-len(t)))*100)) for t in partitions(2, 100))
    asks = [tuple(-x for x in t) + (0,)*(2099-len(t))
            for loss in range(-V[0]+1) for t in partitions(loss, 100)]
    assert len(bids) == 2 and len(set(asks)) == len(asks) == 139
    for quoted in (False, True):
        histogram = Counter()
        for b, a in product(bids, asks):
            assert cross(b, a, 0, quoted) == (2000, (0,), False)
            fill, winners, blank = replay(b, a, 0, quoted, "buy", 2, 2000)
            assert not blank and len(winners) == 1
            histogram[fill, winners[0]] += 1
        assert histogram == {(1999, 2): 139, (2000, 1): 139}
        mode = "quoted" if quoted else "dense"
        for tie in ("low", "high"):
            out = support(s, 2, 2000, mode=mode, tie=tie)
            assert out.pairs() == set(histogram)
            assert out.gross_ticks(1000) == (2002000, 2002998)
        print(mode, dict(histogram))
    # Keep side totals and remove the two mean restrictions.
    relaxed = Snapshot(100, 100, 100, 2000, 99, 2000, 2099,
                       (-2000, 2000), (-209900, 209900))
    # An extra 300 bids below zero and 50 asks above it change only the
    # totals and moments. The signed residual at zero stays at +99.
    bids2 = (-1,)*300 + (0,)*1900 + (2,)*100
    asks2 = (0,)*2099 + (3,)*50
    assert len(asks2)-len(bids2) == -151
    assert sum(p <= 0 for p in asks2)-sum(p >= 0 for p in bids2) == 99
    for mode in ("dense", "quoted"):
        assert cross(bids2, asks2, 0, mode == "quoted") == (2000, (0,), False)
        assert support(relaxed, 2, 2000, mode=mode).bounds == (99, 2000)
        for r in (-50, 0, 77):
            # A single-tick band has a fixed clearing price in both directions.
            x = Snapshot(0, 0, 100, min(100,100+r), r, 100, 100+r, (0,0), (0,0))
            assert support(x, 0, 100, mode=mode).pairs() == {(max(r,0), 0)}
            assert support(x, 0, 23, side="sell", mode=mode).pairs() == {(min(23,max(-r,0)), 0)}
    # A boundary grid for the parameterised family in the opening section.
    checks = 0
    for n, h in product(range(2, 13), range(2, 10)):
        q = n*h
        for quoted in (False, True):
            for b in ((0,)*(q-h)+(2,)*h, (0,)*(q-2*h)+(1,)*(2*h)):
                a = (0,)*(q+h-1)
                assert cross(b, a, 0, quoted)[1] == (0,)
                f, prices, _ = replay(b, a, 0, quoted, "buy", 2, q)
                assert (f, prices) == ((q-1, (2,)) if b[-1] == 2 else (q, (1,)))
                checks += 1
    print("rounded example: 278 books per model; general family:", checks, "checks")


if __name__ == "__main__":
    audit()
