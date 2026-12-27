"""Bound four-candidate electorates by direct pair-count enumeration.

No optimality formula, guessed winner map or congruence is used in the search.
All tests here are NECESSARY. A surviving point need not be realizable.
The actual ballots below are checked against the lone class at each minimum.
"""
from itertools import combinations_with_replacement, permutations
from functools import lru_cache
from pathlib import Path
import re

def check(ok, data):
    if not ok:
        raise AssertionError(data)


def canonical(d, counts):
    x, y, z, u, v, t = counts
    mat = ((0, x, y, z), (d-x, 0, u, v), (d-y, d-u, 0, t), (d-z, d-v, d-t, 0))
    return min((mat[0][a], mat[0][b], mat[0][c], mat[a][b], mat[a][c], mat[b][c])
               for a, b, c in permutations((1, 2, 3)))


def candidates(d, r):
    @lru_cache(None)
    def reduced(x, y):
        # W is preferred to i and j on x and y ballots. The third count
        # p is i over j. The range below includes the triangle cut W,i,j.
        ans = []
        for p in range(max(0, y-x), min(d, d+y-x)+1):
            w, i, j = x+y, d-x+p, 2*d-y-p
            if max(i, j) >= max(w, min(i, j))+r:
                ans.append((p, len({w, i, j}) == 3))
        return ans

    for x, y, z in combinations_with_replacement(range(d+1), 3):
        w = x+y+z
        # Six points per ballot. All three original losers trail W by r.
        if 4*w < 6*d+3*r:
            continue
        uv, vv, tv = reduced(x, y), reduced(x, z), reduced(y, z)
        if not uv or not vv or not tv:
            continue
        for u, f in uv:
            for v, g in vv:
                a = d-x+u+v
                if a > w-r:
                    continue
                # Last triangle: 0 <= u+t-v <= d. Intersect its interval
                # with both remaining conditions b <= w-r and c <= w-r.
                lo = max(v-u, 3*d-z-v-w+r)
                hi = min(d+v-u, w-r-2*d+y+u)
                for t, h in tv:
                    if lo <= t <= hi:
                        b, c = 2*d-y-u+t, 3*d-z-v-t
                        yield canonical(d, (x,y,z,u,v,t)), len({a,b,c}) == 3, f and g and h


def witnesses():
    src = Path(__file__).with_name("main.tex").read_text(encoding="utf-8-sig")
    profiles = {}
    for label, row in re.findall(r"^(\d+) & \\ball\{([^}]+)\}", src, re.M):
        votes = []
        for term in row.split(" + "):
            *n, order = term.split()
            check(sorted(order) == sorted("WABC"), term)
            votes.extend([order]*int(n[0] if n else 1))
        d = len(votes)
        check(str(d) == label, d)
        counts = tuple(sum(v.index(i)<v.index(j) for v in votes)
                       for i,j in ("WA","WB","WC","AB","AC","BC"))
        gaps, distinct, winners = [], [], []
        for out in ("", "A", "B", "C"):
            order = "WABC".replace(out, "")
            scores = {a: sum(len(order)-1-v.replace(out, "").index(a) for v in votes)
                      for a in order}
            first, second, *_ = sorted(scores.values(), reverse=True)
            gaps.append(first-second)
            distinct.append(len(set(scores.values())) == len(order))
            winners.append(max(scores, key=scores.get))
        check(winners == ["W","B","C","A"], winners)
        if d == 17:
            check(counts[:3] == (9,9,9), counts)
        profiles[d] = canonical(d,counts), min(gaps), distinct[0], all(distinct[1:])
    return profiles


def main():
    profiles = witnesses()
    check(sorted(profiles)==[14,17,21,27], list(profiles))
    for r in (1,2):
        pending = {(a,b) for a in (0,1) for b in (0,1)}
        for d in range(1,max(profiles)+1):
            feasible = {key:set() for key in pending}
            for mat,i,j in candidates(d,r):
                for a,b in pending:
                    if i>=a and j>=b:
                        feasible[a,b].add(mat)
            for (a,b), classes in sorted(feasible.items()):
                if not classes:
                    continue
                check(d in profiles,(d,r,a,b))
                mat,gap,i,j = profiles[d]
                check(gap>=r and i>=a and j>=b and classes=={mat},(d,r,a,b,classes))
                print(f"r={r} regime={a}{b} minimum={d} classes={len(classes)}",mat)
                pending.remove((a,b))
            if not pending:
                break
        check(not pending,pending)

if __name__ == "__main__":
    main()
