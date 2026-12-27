"""Audit the bilingual manuscript directly. Python 3.10+, standard library."""
from collections import Counter
from itertools import permutations, product, combinations
from pathlib import Path
import re

HERE = Path(__file__).resolve().parent
TEX = (HERE / "main.tex").read_text(encoding="utf-8")
MODES = list(product(range(2), repeat=2))


def require(ok, message):
    if not ok:
        raise ValueError(message)


def tally(votes, names, out="-"):
    scores = dict.fromkeys(names.replace(out, ""), 0)
    for rank, count in votes.items():
        require(sorted(rank) == sorted(names) and count >= 0, (rank, count))
        for i, x in enumerate(rank.replace(out, "")[::-1]):
            scores[x] += count*i
    return scores


def counts(votes, edges):
    return tuple(sum(n for p, n in votes.items() if p.index(i) < p.index(j))
                 for i, j in edges)


def canonical4(matrix):
    # The chosen winner map is fixed, so only the three rotations act.
    p, n = matrix[:3], matrix[3:]
    return min(p[i:]+p[:i]+n[i:]+n[:i] for i in range(3))


def screen4(d, r, a):
    """Superset search. No mod-7 filter or attaining profile used.
    Enumerate W's three counts and all three winner leads compatible
    with the cyclic triangle inequality, then recover the remaining counts.
    Even non-realizable matrices and ties in reduced scores are allowed
    through unless excluded by these necessary inequalities.
    """
    for w in range((6*d + 3*r + 3*a + 3)//4, (5*d - 3*r)//3 + 1):
        spare = 5*d-3*w-3*r
        for x, y, z in product(range(spare+1), repeat=3):
            if x+y+z > spare:
                continue
            for u in range(d+1):
                for v in range(max(0, w-u-d), min(d, w-u)+1):
                    p = (u, v, w-u-v)
                    n = tuple(2*p[i]+p[(i+1)%3]-d+r+e for i, e in enumerate((x, y, z)))
                    if min(n) < 0 or max(n) > d:
                        continue
                    s = [2*d-p[i]+n[i]-n[i-1] for i in range(3)]
                    if max(s) <= w-r and (not a or len(set(s)) == 3):
                        yield canonical4(p+n)


def check_bound():
    """Reconstruct the margins of the lifting proof and delete each loser."""
    for k, m in product(range(1, 11), range(1, 16)):
        n = k+m
        R = [[0]*n for _ in range(n)]
        if (k,m) == (1,3):
            R[0][1], R[0][2], R[1][2] = 1,-1,1
        elif (k,m) == (2,4):
            R[0][1], R[1][2] = -12,-6
            for i in range(3):
                R[i][3] = 1
        elif m >= k+3:
            for i in range(m-1):
                R[i][i+1] = i+1
        elif m > k:
            for i in range(m-1):
                R[i][m-1] = 1
        for i,j in combinations(range(n), 2):
            R[j][i] = -R[i][j]
        T = list(map(sum,R))
        H = [[n*R[i][j]-T[i]+T[j] for j in range(n)] for i in range(n)]
        require(all(sum(row)==0 for row in H), "lift")
        d = 1+n*sum(abs(x) for row in H for x in row)
        if (k,m) in ((1,3),(2,4)):
            require(d == (97 if k == 1 else 2233), "ballot pairs")
        order = list(range(m,n))+list(range(m))
        hits = 0
        for out in range(-1,m):
            names = [i for i in order if i != out]
            scores = {i: sum(n*H[i][j] for j in names)+len(names)-1-names.index(i)
                      for i in names}
            require(len(set(scores.values())) == len(names), "lifted ties")
            chosen = sorted(names, key=scores.get, reverse=True)[:k]
            if out == -1:
                require(chosen == order[:k], "initial committee")
            elif max(chosen) < m:
                hits += 1
        require(hits == (0 if m<=k else m-int(m==k+1 or (k>=3 and m==k+2))),
                (k,m,hits))
    print("Theorem 1: 150 lifted examples OK")


def check_corollary(seeds):
    lines = TEX.split(r"\sub{两两对决与三人重选}")[1].split(r"\bottomrule")[0]
    table = [list(map(int, re.findall(r"\d+", line))) for line in lines.splitlines()
             if re.match(r"^[12] & [01] & ",line)]
    require(len(table)==4, "corollary table")
    for row, (j,a) in zip(table, product((1,2), (0,1))):
        d = (14+3*a if j==1 else 21+6*a)
        require(row[:3]==[j,a,d], "seed label")
        v = seeds[d]
        p = list(counts(v, ("WA","WB","WC")))
        mu = [2*e-d for e in p]
        above, below = [], []
        for out, winner, last in zip("ABC","BCA","CAB"):
            scores = tally(v,"WABC",out)
            above.append(scores[winner]-scores["W"])
            below.append(scores["W"]-scores[last])
        require(row[3:]==p+mu+above+below, ("corollary row",d))
        # Read the equality parameters in the cyclic order used in Sec. 4.3.
        init = tally(v,"WABC")
        names = {14:"CAB",27:"BCA"}.get(d,"ABC")
        gamma = [init["W"]-init[x]-j for x in names]
        z = [above["BCA".index(x)]-j for x in names]
        label = f"$2q+{j}$ &{a}&"
        eqrow, = [line for line in TEX.splitlines() if line.startswith(label)]
        params = [list(map(int,t.split(","))) for t in re.findall(r"\(([\d,]+)\)",eqrow)]
        E = sum(gamma)-3*a
        F = 5*d-3*init["W"]-3*j
        require(params == [[E,F],gamma,z], ("equality parameters",d))
        require(int(eqrow.split("&")[2]) == 3*E+4*F == 2*d-21*j-9*a, "D")
        require(min(above+below)>0 and (mu==[2,0,0] if d==14 else min(mu)>0),
                ("corollary inequalities",d))
        if d==21:
            require(mu+above+below==[1]*3+[2]*3+[5]*3, "increments")
    # Four-voter example, Brandt et al., author manuscript, sec. 4.6.
    ref = {"ADBC":2, "DBCA":1, "BACD":1}
    comparison = TEX.split("Recount of the four-voter example")[1].split(r"\bottomrule")[0]
    reported = [line.split(" & ") for line in comparison.splitlines()
                if re.match(r"^(\\bi\{无\}|\$[BCD]\$)",line)]
    require(len(reported)==4, "comparison table")
    for out, winner, cells in zip("-BCD","AAAB",reported):
        row = tally(ref, "ABCD", out)
        require(cells[1:5]==[str(row.get(x,"--")) for x in "ABCD"] and
                cells[5].startswith("$"+winner+"$"), "comparison scores")
        require(row[winner]>max(r for x,r in row.items() if x!=winner), (out,row))
    print("Corollary 1: all 4 rows, 21-vote increments and published comparison OK")


def check_identities6():
    # Linear identities suffice to check on each single ballot.
    for rank in permutations("ABPQRU"):
        v = {"".join(rank):1}
        def margin(i,j):
            return 1 if rank.index(i)<rank.index(j) else -1
        def H(i,j):
            row=tally(v,"ABPQRU",j)
            return 2*row[i]-row["A"]-row["B"]
        L = "PQRU"
        s = tally(v,"ABPQRU")
        t = {i:(margin("A",i)+margin("B",i))//2 for i in L}
        T = sum(t.values())
        G = {i:s["A"]+s["B"]-2*s[i] for i in L}
        require(sum(G.values())==6*T, "sum G")
        for i in L:
            require(G[i]==T+2*t[i]-sum(margin(i,j) for j in L if i!=j), "G")
            require(2*G[i]+sum(H(i,j) for j in L if i!=j)==-3*t[i], "sum H")
            for j in L:
                if i!=j:
                    require(H(i,j)==t[j]-margin(i,j)-G[i], "H")
        D = margin("P","R")-margin("P","Q")-margin("Q","R")
        reduced = 3*G["R"]+3*H("R","P")+5*t["Q"]+7*t["R"]+H("Q","U")+2*H("R","U")
        grouped = (5*G["Q"]+10*G["R"]+20*G["U"]+3*H("R","P")+4*H("U","P")
                   +9*H("U","Q")+11*H("U","R")+6*H("Q","U")+9*H("R","U"))
        final = (G["P"]+H("P","Q")+2*G["R"]+2*H("R","P")+H("R","U")
                 -T+t["Q"]+4*t["R"]+t["U"])
        require(abs(D)==1 and D==reduced==grouped==final, ("D",rank))
    # Outside this box 4*u+3*v-6*b exceeds the maximum minimal cost 8.
    for t,b in product(range(3),range(2)):
        legal = [(4*u+3*v-6*b,u,v) for u,v in product(range(6),repeat=2)
                 if (u+t)%3==0 and (u-v)%2==0 and (not b or u!=v)]
        require([row for row in legal if row[0]==min(legal)[0]] ==
                [( (0,8-6*b,7)[t], *[(0,2*b),(2,0),(1,1+2*b)][t])], ("cost",t,b))
    print("Theorem 3: all 720 ballots, linear identities and 6 residue cases OK")


def check4():
    for p in permutations("WABC"):
        v = {"".join(p): 1}
        s = tally(v, "WABC")
        def lead(i, j):
            row = tally(v, "WABC", j)
            return row[i] - row["W"]
        lhs = (6*(s["W"]-s["A"])+9*(s["W"]-s["C"])+7*lead("C","A")
               +5*lead("C","B")+8*lead("A","C"))
        require(lhs == 2*sum(counts(v, ["AB","BC","CA"]))-3 <= 1, p)
        # Verify the cyclic identity on the linear basis, setting r=0.
        z = [lead(i,j) for i,j in zip("ABC","CAB")]
        a,b,c = counts(v, ["WA","WB","WC"])
        require(s["A"] == 2+b-2*c+z[0]-z[2], "score A")
        require(s["A"]+2*s["B"]+4*s["C"]==14-7*b-z[0]-2*z[1]+3*z[2], "mod 7")
    seeds = {}
    rows = re.findall(r"^(\d+) & \\ball\{([0-9WABC +]+)\} & (.*)\n (.*)$", TEX, re.M)
    for d, terms, first, second in rows:
        votes = Counter()
        for term in terms.split(" + "):
            votes[term[-4:]] += int(term[:-4].strip() or 1)
        require(sum(votes.values()) == int(d), terms)
        seeds[int(d)] = votes
        printed = re.findall(r"\(([\d,]+)\)", first + second)
        for out, ix in zip("-ABC", (2,0,1,3)):
            require(list(map(int, printed[ix].split(","))) ==
                    list(tally(votes, "WABC", out).values()), (d, out))
    require(sorted(seeds) == [14,17,21,27], "four seeds")
    check_corollary(seeds)
    for r in range(1, 13):
        for a in (0, 1):
            q, j = divmod(r-1, 2)
            base = ((14,17),(21,27))[j][a]
            limit = 21*q+base
            require(limit < 35*r, "non-cycle")
            votes = seeds[base].copy()
            for _ in range(q):
                votes.update(seeds[21])
            for out, winner in zip("-ABC","WBCA"):
                s = tally(votes, "WABC", out)
                require(s[winner]-max(s[x] for x in s if x != winner) >= r, (s, out))
                if out != "-":
                    require(sorted(s,key=s.get)[1]=="W", "strict runner-up")
                if a or out != "-":
                    require(len(set(s.values())) == len(s), (out, s))
            mu = [2*h-limit for h in counts(votes, ("WA","WB","WC"))]
            require(mu==[2,0,0] if limit==14 else min(mu)>0, "pairwise outcome")
            expected = canonical4(counts(votes, ("WA","WB","WC","AB","BC","CA")))
            found = {(d, mat) for d in range(1,limit+1) for mat in screen4(d,r,a)}
            require(found == {(limit, expected)}, (r, a, found))
    print("1 seat: 24 ballot identities, 4 printed profiles, r=1..12 all minima and orbits OK")


def check6():
    rows = re.findall(r"^\\texttt\{([ABPQRU]{6})\}" + r" & (\d+)"*8 + r"\\\\$", TEX, re.M)
    require(len(rows) == 13, "six-candidate table")
    bases = [Counter({z[0]: int(z[i]) for z in rows}) for i in range(1, 9)]
    v00,v01,v10,v11,j2,k2,j3,k3 = bases
    starts = [v00,v01,v10,v11,j2,k2,v10+v00,v10+v01,j3,k3,v10+j2,v10+k2]
    def block(label):
        line, = [t for t in TEX.splitlines() if "}{"+label+"}" in t]
        return re.findall(r"\\texttt\{([ABPQRU]{6})\}", line)
    old, new = block("Out"), block("In")
    edges = list(combinations("ABPQRU", 2))
    require(len(old)==len(new)==5 and counts(Counter(old),edges)==counts(Counter(new),edges),
            "balanced trade")
    printed = [list(map(int, line.rstrip("\\").split("&")[1:])) for line in TEX.splitlines()
               if line.startswith((r"\bi{初选}",r"\bi{删}")) and line.count("&")==8]
    require(len(printed) == 5, "score rows")
    win = dict(zip("-PQRU", ("AB","RU","PU","QU","QR")))
    for row, (out, pair) in zip(printed, win.items()):
        require(row == [min(tally(v,"ABPQRU",out)[x] for x in pair) for v in bases], out)
    params = re.findall(r"\((\d+),(\d+)\)", TEX.split("Parentheses show")[-1].split(
        r"\par\endgroup")[0])
    require(len(params) == 12, "printed starting points")
    tested = 0
    for r in (1,2,3,4,5,6,1000,1001,1002):
        q, j = divmod(r-1,3)
        for i, (a,b) in enumerate(MODES):
            v = starts[4*j+i].copy()
            v.update({p: q*n for p,n in j3.items()})
            t = (r-a)%3
            d = 154*r+75*a+60*b+(0,8-6*b,7)[t]
            k = 264*r+120*a+102*b+(0,16-6*b,11)[t]
            x0 = -k%6
            y0 = (k-5*x0)//6
            require(tuple(map(int, params[4*j+i])) == (x0, y0-132*q), "start")
            require(v["PURQAB"] >= y0//5, "movable ballots")
            signs = [b+int(t==2), b,b,b]
            matrices = set()
            steps = range(y0//5+1) if r <= 3 else (0,y0//5)
            for step in steps:
                for target in product(*[sorted({n,-n}) for n in signs]):
                    w = v.copy()
                    w["PURQAB"] -= step
                    w["URQABP"] += step
                    for _ in range(max(0,-min(target))):
                        w.subtract(old)
                        w.update(new)
                    for name, e in zip("PQRU", target):
                        for _ in range(-e):
                            src, = [p for p in new if "B"+name+"A" in p]
                            w[src] -= 1
                            w[src.replace("B"+name+"A", "A"+name+"B")] += 1
                            w["ABRQPU"] -= 2
                            w["BARQPU"] += 2
                    require(sum(w.values()) == d, "total")
                    for out, pair in win.items():
                        s = tally(w, "ABPQRU", out)
                        gap = min(s[x] for x in pair)-max(s[x] for x in s if x not in pair)
                        require(gap == r, (r,a,b,step,target,out,gap))
                        require(s["A"]-s["B"] == (a, *target)["-PQRU".index(out)], "signs")
                        if (a if out=="-" else b):
                            require(len(set(s.values())) == len(s), "tie")
                        if out == "-":
                            require(s["Q"]-s["P"]-a == x0+6*step, "x")
                        if out == "Q":
                            require(s["P"]-s["U"]-b == y0-5*step, "y")
                        if out == "P":
                            uv = tuple(2*s[x]-s["A"]-s["B"]-2*r-b for x in "UR")
                            require(uv == ((0,2*b),(2,0),(1,1+2*b))[t], "P-deletion")
                    x, y = x0+6*step, y0-5*step
                    u, vgap = uv
                    require(3*d==198*r+105*a+66*b+4*u+6*vgap+5*x+6*y, "elimination")
                    mat = counts(w, edges)
                    if not a:
                        reverse = {p.translate(str.maketrans("AB","BA")): n for p,n in w.items()}
                        mat = min(mat, counts(reverse, edges))
                    matrices.add(mat)
                    tested += 1
            factor = [1,8,1+int(t==2),16][i]
            require(len(matrices) == factor*len(steps), "orbit count")
    print("2 seats: 8 printed bases, 12 starts and", tested, "constructed profiles OK")


if __name__ == "__main__":
    check_bound()
    check4()
    check_identities6()
    check6()
