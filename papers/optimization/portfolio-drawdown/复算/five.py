"""Verify the five-stock cap counterexample on the actual integer grid.
No basis or outside data. Cent offsets from 5 yuan. 100 shares per lot.
Run Python 3.10+ without -O.
"""
from fractions import Fraction as F
from itertools import product
from math import gcd

w = (296912, 507401, 1108625, 595561, 1)
h = (36, 33, 24, 34)
T = 500*sum(w)
opening = (0, 0, 0, 0, 22)
closing = (-35, 32, -23, 33, 2)
d = F(14, T+65)


def base(p):
    return sum(x*y for x,y in zip(w[:4],p))


def values(p):
    a = T + base(p) + p[4]
    return (a,) + tuple(a - (x-y)*u for x,y,u in zip(p,opening,w))


def band():
    lo, hi = (1-d)*(T+22)-T, (T+52)/(1-d)-T
    assert 8 < lo < 9 and 66 < hi < 67
    rows, partial, iterations = [], [], 0
    for q in product(*(range(-v,v+1) for v in h[:3])):
        iterations += 1
        y = base(q)
        # -13 <= y+w[3]*k <= 66. All arithmetic stays integral.
        l = max(-h[3], -((y+13)//w[3]))
        r = min(h[3], (66-y)//w[3])
        for k in range(l,r+1):
            u = q+(k,)
            v = base(u)
            partial.append((v,u))
            rows.extend(u+(j,) for j in range(max(0,9-v),min(22,66-v)+1))
    assert iterations == 73*67*49 and len(partial) == 32 and len(rows) == 451
    assert set(v for v,_ in partial) == set(range(-7,8)) | {50}
    assert [u for v,u in partial if v==50] == [closing[:4]]
    return rows,partial


def count_tasks(rows):
    a, b = (dict((p,values(p)[k]) for p in rows) for k in (0,5))
    roles = {('extreme',i,sgn):{p for p in rows if p[i]==sgn*H}
             for i,H in enumerate(h) for sgn in (-1,1)}
    roles['low5'] = {p for p in rows if p[-1]==0}
    for j in ('peakA','troughA','peak5','trough5'):
        roles[j] = set()
    for p,q in product(rows,repeat=2):
        gap = (T+65)*(a[p]-a[q])-14*a[p]
        if gap > 0:
            continue
        if not gap:
            roles['peakA'].add(p)
            roles['troughA'].add(q)
        if (T+65)*(b[p]-b[q]) >= 14*b[p]:
            roles['peak5'].add(p)
            roles['trough5'].add(q)
    assert len(roles)==13
    taken = {opening,closing}
    for lab,choices in roles.items():
        assert choices and taken.isdisjoint(choices), lab
        taken.update(choices)
    print("Role counts:", [len(v) for v in roles.values()])
    return roles


def inspect(path, rows):
    assert path[0]==opening and path[-1]==closing and set(path)<=set(rows)
    assert tuple(map(min,zip(*path))) == tuple(-x for x in h)+(0,)
    assert tuple(map(max,zip(*path))) == h+(22,)
    return [max(F(max(c[:i+1])-x,max(c[:i+1])) for i,x in enumerate(c))
            for c in zip(*(values(p) for p in path))]


def main():
    if not __debug__:
        raise SystemExit("Re-run without -O.")
    assert T==1254250000 and gcd(14,T+65)==1
    rows,partial = band()
    roles = count_tasks(rows)
    print("Admissible partial and full rows:",len(partial),len(rows))
    print("T =",T,"cap =",d)
    def flat(role):
        u, = {p[:4] for p in roles[role]}
        return u+(15-base(u),)
    arms = [flat(('extreme',i,sgn)) for i in range(4) for sgn in (-1,1)]
    extras = [flat('peak5'),flat('trough5')]
    cap = [closing[:4]+(j,) for j in (15,1)]
    for take5,takeA,m in [(False,True,11),(True,False,11),(True,True,13)]:
        path = [opening]+arms+extras*take5+[closing[:4]+(0,)]+cap*takeA+[closing]
        report = inspect(path,rows)
        assert len(path)==m+2 and report[0]<=d and min(report[1:5])>=d
        assert (report[0]==d)==takeA and (report[5]>=d)==take5
        if m==11:
            assert report==inspect([opening]+path,rows)
        print("Interior",m,"A =",report[0],"B5 =",report[5],"big columns pass")
    print("Verified F_11=F_12=F_13=d, G_11<=G_12<d and G_13=d (cap model).")

    # Exact integer jumps under the cap. Track all legal pairs.
    markers = [set(),set()]
    data = [(base(x)+x[-1],base(x)) for x in rows]
    for (a,b),(z,t) in product(data,repeat=2):
        if (T+65)*(a-z)>14*(T+a):
            continue
        if a-z>=14:
            markers[0].add((a,z))
        if b-t>=14:
            markers[1].add((b,t))
    assert markers == [{(65,51),(66,52)}, {(7,-7)}]
    arms9 = [arms[0][:4]+(9-base(arms[0]),)] + arms[1:]
    low = [closing[:4]+(0,)]
    points = [opening]+arms9+extras+low+[closing]
    assert len(points)==13 and min(inspect(points,rows))==F(13,T+22)
    points = [opening]+arms+extras+low+[closing[:4]+(16,),closing]
    assert len(points)==14 and min(inspect(points,rows))==F(14,T+66)
    assert {base(p) for p in arms}=={-6,-3,-2,2,3,6}
    points = [opening]+arms+extras[1:]+low+cap+[closing]
    assert len(points)==14 and min(inspect(points,rows))==F(13,T+28)
    points = [opening]+arms+low+cap+[closing]
    assert min(inspect(points,rows))==F(12,T+28)
    print("Cap G_11 = 13/(T+22), G_12 = 14/(T+66).")
    print("Exact-d F=G, m=11,12,13: 12/(T+28), 13/(T+28), d.")


if __name__=='__main__':
    main()
