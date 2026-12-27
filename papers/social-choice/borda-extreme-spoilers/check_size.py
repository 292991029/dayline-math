"""Integer check of the matching and cut construction in Section 6."""
from collections import Counter
from itertools import combinations


def profile(k,m,path):
    n=k+m
    names=list(range(n))
    losers=names[:m]
    incumbents=names[m:]
    T=[1]*(m-1)+[1-m]+[0]*k
    R=[[0]*n for _ in names]
    rows=Counter()
    def add(a,b,factor):
        assert sorted(a)==names and sorted(b)==names
        rows[tuple(a)]+=factor*(n-1)
        rows[tuple(b)]+=factor*(n-1)
    for i in range(m-1):
        j=i+1 if path else m-1
        R[i][j]=i+1 if path else 1
        R[j][i]=-R[i][j]
    if path:
        matchings=[[(j,j+1) for j in range(bit,m-1,2) if j+1>=power]
                   for bit in [0,1] for power in range(1,m)]
    else:
        matchings=[[(i,m-1)] for i in range(m-1)]
    for M in matchings:
        if not M:
            continue
        used={x for e in M for x in e}
        assert len(used)==2*len(M)
        blocks=M+[(x,) for x in names if x not in used]
        add([x for e in blocks for x in e],[x for e in reversed(blocks) for x in e],n)
    for u in range(1-m,1):
        lo=[i for i in names if T[i]<=u]
        hi=[i for i in names if T[i]>u]
        add(lo+hi,lo[::-1]+hi[::-1],1)
    assert sum(rows.values()) <= 2*(n-1)*(n*(2*m-3)+m)
    for i,j in combinations(names,2):
        margin=sum(v*(1 if w.index(i)<w.index(j) else -1) for w,v in rows.items())
        assert margin==2*(n-1)*(n*R[i][j]-T[i]+T[j])
    rows[tuple(incumbents+losers)]+=1
    hits=0
    for x in [-1]+names:
        live=[y for y in names if y!=x]
        scores=Counter()
        for w,q in rows.items():
            for pos,y in enumerate(y for y in reversed(w) if y!=x):
                scores[y]+=pos*q
        assert len(set(scores.values()))==len(live)
        winners=set(sorted(live,key=scores.get,reverse=True)[:k])
        if x==-1:
            assert winners==set(incumbents)
        elif x in losers:
            hits+=winners.issubset(losers)
    assert hits==m if path else hits==m-1
    return sum(rows.values())


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions required')
    n=0
    for k in range(1,9):
        for m in range(k+1,k+9):
            if (k,m) in [(1,3),(2,4)]:
                continue
            d=profile(k,m,m>=k+3)
            if (k,m)==(3,6):
                print('3 of 9 with distinct scores, constructive upper bound',d)
            n+=1
    print(n,'star/path constructions checked, including deletion of any name')
