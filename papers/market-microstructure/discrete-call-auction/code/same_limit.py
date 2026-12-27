"""Two counterfactual buy sizes, one frozen book and one limit.

The oracle ranks each legal tick directly using full price queues.
No inference about the opening feed or actual fills.
"""
from itertools import combinations_with_replacement as comb, product
from bisect import bisect_left, bisect_right


def increments(large, small_size):
    """The exact endpoints of F(q2)-F(q1), for the same side and limit."""
    if not 0 < small_size < large.size:
        raise ValueError("need 0 < q1 < q2")
    if large.bounds is None:
        return None
    return tuple(max(0, f-small_size) for f in large.bounds)


def outcomes(buy, sell, limit, q, ref, quoted, high):
    """Inputs are sorted tuples of prices, one entry per share."""
    offers=tuple(sorted(buy+(limit,)*q))
    winner=None
    for p in (set(offers+sell) if quoted else range(min(offers+sell),max(offers+sell)+1)):
        demand=len(offers)-bisect_left(offers,p)
        supply=bisect_right(sell,p)
        m=min(demand,supply)
        if not m or len(offers)-bisect_right(offers,p)>m or bisect_left(sell,p)>m:
            continue
        rank=(-m,abs(demand-supply),abs(p-ref),-p if high else p)
        if winner is None or rank<winner[0]:
            own=min(q,max(0,m-(len(buy)-bisect_left(buy,limit))))
            winner=rank,p,own
    if not winner:
        return None
    return winner[1:]


def example():
    # Simultaneously hold all four exact aggregate fields fixed.
    # Prices are cents. Four old buy lots, ask volume 499 at the reference.
    # All buys must be at or above 1000 because matched quantity equals Tb.
    # A total of four upward ticks makes an individual offset above 4 impossible.
    z=[]
    for lots in comb(range(1000,1005),4):
        if sum(lots)!=4004:continue
        buy=tuple(p for p in lots for _ in range(100))
        sell=(1000,)*499
        for quoted,high in product((False,True),repeat=2):
            assert outcomes(buy,sell,1001,0,1000,quoted,high)==(1000,0)
            p,x=outcomes(buy,sell,1001,200,1000,quoted,high)
            r,y=outcomes(buy,sell,1001,300,1000,quoted,high)
            z.append((x,p,y,r,y*r-x*p))
    assert set(z)=={(99,1001,99,1001,0),(199,1001,199,1001,0),
                    (200,1000,299,1001,99299),(200,1000,300,1000,100000)}
    assert len(z)==20
    for quoted,high in product((False,True),repeat=2):
        b,a=(1001,)*100,(1000,)*200
        assert [outcomes(b,a,1001,q,1000,quoted,high) for q in (0,100,200)]==[(1000,0),(1000,100),(1001,100)]
    return sorted(set(z))


def verify():
    if not __debug__:
        raise SystemExit("Run without -O")
    books=checks=repriced=0
    queues=[t for n in range(1,4) for t in comb((1,2,3,4),n)]
    for b,a in product(queues,repeat=2):
        if b[-1]<a[0]:continue
        books+=1
        for quoted,high in product((False,True),repeat=2):
            p0,_=outcomes(b,a,1,0,2,quoted,high)
            for k in range(p0,5):
                out=[outcomes(b,a,k,q,2,quoted,high) for q in range(1,5)]
                for i in range(3):
                    p,x=out[i]
                    for r,y in out[i+1:]:
                        u=i+1
                        assert x==min(u,y)
                        diff=r*y-p*x
                        if y:
                            assert p0<=p<=r<=k
                        if y<u:
                            assert diff==0
                        assert p0*(y-x)<=diff<=k*(y-x)+u*(k-p0)
                        repriced+=int(y==x>0 and diff>0)
                        checks+=1
    assert repriced
    # Cross-check the support API only after the per-order oracle has finished.
    import sys
    from pathlib import Path
    sys.path.insert(0,str(Path(__file__).resolve().parent))
    from support import Snapshot,support
    s=Snapshot(100,100,100,400,99,400,499,(4,4),(0,0),0)
    a,b=(support(s,1,q) for q in (200,300))
    zs=example()
    assert set(a.pairs())=={(x,p-1000) for x,p,y,t,c in zs}
    assert set(b.pairs())=={(y,t-1000) for x,p,y,t,c in zs}
    assert increments(b,200)==(0,100)
    assert {max(0,y-200) for y,t in b.pairs()}=={0,99,100}
    assert b.gross_ticks(1000)[1]-a.gross_ticks(1000)[0]==200901
    print("Frozen-book example (shares, cents, shares, cents, delta cents)",example())
    print("Books, size comparisons, same fills but higher cost:",books,checks,repriced)


if __name__=='__main__':
    verify()
