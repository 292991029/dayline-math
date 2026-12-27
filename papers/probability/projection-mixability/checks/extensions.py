"""Exact finite checks for the star-unimodal estimates, moment products and distinct laws.

All input geometry is reconstructed here. The saddle point weights come from
menus_exact.json, but the primal counts, pointwise dual constraints and
costs are checked from scratch. No optimiser or numerical library is used.
Division by sqrt(p) is performed as division by p on quadratic costs.
"""
from fractions import Fraction as F
from itertools import product, combinations
from pathlib import Path
from math import lcm
import json

ROOT = Path(__file__).resolve().parent


def require(condition, label):
    if not condition:
        raise ArithmeticError(label)


def moment_levels():
    """Finite Stieltjes products and a negative control one degree higher."""
    tests = 0
    for n in range(3, 10):
        b = 2*n*(n-1)+1
        # Multiplication by a common nonzero scalar does not affect the weights.
        c = [1]
        for degree in range(13):
            c = [u*b**degree-v for u, v in zip(c+[0], [0]+c)]
            if degree < 2:
                continue
            z = [b**j for j in range(len(c))]
            delta = [F(2*i+1-n, 2*n*n) for i in range(n)]
            normaliser = sum(map(abs, c))
            M2 = F(sum(abs(t)*x*x for x,t in zip(z,c)),normaliser)
            common = []
            for j,t in enumerate(c):
                pr = [F(1,n)+d*(1 if t>0 else -1) for d in delta]
                require(sum(pr)==1 and min(pr)>0 and len(set(pr))==n, "positive roles")
                common.append(pr)
            # Each entry is the coefficient of the final vector before division
            # by sqrt(n-1). Verify all conditional moments on the split level.
            for k in range(degree+2):
                sign = (-1)**k
                gap = (n-1)**k-sign
                values = [sum(abs(t)*x**k*(sign+gap*r[i])
                              for x,t,r in zip(z,c,common))/normaliser
                          for i in range(n)]
                if k <= degree:
                    require(len(set(values))==1, "matched marginal moments")
                else:
                    require(len(set(values))==n, "first different moment")
                if k == 1:
                    require(values[0]==0, "centering")
                if k == 2:
                    require(values[0]==(n-1)*M2, "second moment contribution")
            tests += 1
    print("Moment products:",tests,"finite cases including the first unmatched degree.")


def bounds():
    # If a scalar zero-sum row has two entries above half in absolute
    # value, the remaining one is below half. This caps the submix at 3/8.
    half_mass = F(1, 2)**3
    m = 3*half_mass
    overlap = F(49, 50)**3 - half_mass - 2*m
    require(overlap > F(1, 16), "uniform overlap")
    mesh = F(1, 1000)
    require(F(7, 10)**2 < F(1, 2) and F(7, 10)-2*mesh > F(1, 2),
            "inverse norm < 2")
    require((1-6*mesh)/(1+6*mesh) > F(49, 50), "normalised coefficients")
    # Bounds on the radial derivative of the compensator.
    require(2/(1+F(1, 4))**2 > 1, "outer annulus")
    require(2*F(1, 25) == 2/(1+F(2)**2)**2, "inner ball")
    # Exhaust integer counts in the proof and in the changed-centres example.
    total = 0
    for n in range(3, 41):
        for i in range(1, n+1):
            for j in range(n-i+1):
                for h in range(n-i-j+1):
                    if (i,j,h) == (1,n-2,1):
                        continue
                    code = 6*((n-2)*i-j)+3*(i+h-2)
                    require(abs(code) >= 3*(i+h), ("integer bound",n,i,j,h))
                    total += 1
    alternate = [min(abs(6*i-4*j+2*h-4)-i-h
                     for j in range(4-i) for h in range(4-i-j)
                     if (i,j,h) != (1,1,1)) for i in range(1,4)]
    require(alternate == [1,2,11], "changed locations")
    require(F(24,17)**2 / 60 == F(48,1445), "changed scale")
    print("Star overlap >=", overlap, "> 1/16. Count patterns:",total,
          "changed-location minima:",alternate)


def rank(columns):
    a = [list(map(F,row)) for row in zip(*columns)]
    k = 0
    for j in range(len(columns)):
        pivot = next((i for i in range(k,len(a)) if a[i][j]),None)
        if pivot is None:
            continue
        a[k],a[pivot] = a[pivot],a[k]
        for i in range(k+1,len(a)):
            f = a[i][j]/a[k][j]
            a[i] = [x-f*y for x,y in zip(a[i],a[k])]
        k += 1
    return k


def times(t,x):
    return tuple(t*u for u in x)


def dot(a,b):
    return sum(x*y for x,y in zip(a,b))


def covariance(xs,pr):
    return tuple(tuple(sum(t*x[i]*x[j] for t,x in zip(pr,xs))
                       for j in range(4)) for i in range(4))


def example():
    basis = [(1,0,0),(0,1,1),(0,1,-1)]
    z = basis + [tuple(F(3*x+s*4*y,5) for x,y in zip(a,b))
                 for a,b in combinations(basis,2) for s in [1,-1]]
    original = [(7,0,0,0),(-8,0,0,0),(-2,0,0,0)]
    original += [(1+s*x,s*y,s*w,0) for x,y,w in z for s in [1,-1]]
    pr0 = [F(1,15),F(1,15),F(4,15)] + [F(1,30)]*18
    sigma0 = covariance(original,pr0)
    xs = [original.copy() for _ in range(3)]
    weights = pr0.copy()
    cols = []
    for j in range(2,10):
        d = 100**(j-1)
        v = (1,j**2,j**4,j**6)
        u = [times(t,v) for t in (1,j,-1-j)]
        require(all(sum(y)==0 for y in zip(*u)), "zero-sum columns")
        for b in product((-1,0,1),repeat=3):
            if len(set(b)) > 1:
                require(abs(dot(b,[x[0] for x in u]))>=1,"signed subcolumn")
        cols.append(u)
        for i in range(3):
            xs[i] += [times(d,u[i]),times(-d,u[i])]
        weights += [F(1,2*d*d)]*2
    require(rank([a+b+c for a,b,c in cols])==8,"strict lift")
    p = 1/sum(weights)
    mass = [p*t for t in weights]
    require(sum(mass)==1 and min(mass)>0,"probabilities")
    covs = []
    for i,states in enumerate(xs):
        require(len(states)==len(set(states))==37,"state counts")
        require(all(dot(row,mass)==0 for row in zip(*states)),"centred")
        actual = covariance(states,mass)
        sigma = tuple(tuple(sigma0[a][b]+sum(u[i][a]*u[i][b] for u in cols)
                            for b in range(4)) for a in range(4))
        require(actual == tuple(times(p,row) for row in sigma),"covariance")
        require(rank(sigma)==4,"positive definite covariance")
        covs.append(sigma)
    require(len(set(covs))==3,"distinct covariances")
    print("Joint support columns have rank 8. Marginal covariance ranks 4,4,4.")
    print("First variances after normalisation:", ", ".join(str(s[0][0]) for s in covs))

    # Work on the numerator lattice for 5 times each aggregate vector.
    triples = []
    min_mixed = None
    for ids in product(range(37),repeat=3):
        xyz = [sum(x) for x in zip(*(xs[i][idx] for i,idx in enumerate(ids)))]
        if min(ids)<21<=max(ids):
            min_mixed = abs(xyz[0]) if min_mixed is None else min(min_mixed,abs(xyz[0]))
            require(abs(xyz[0])>=80,"separated new levels")
        coords = [F(5*x) for x in xyz[:3]]
        require(all(x.denominator==1 for x in coords),"lattice")
        x,y,w = [int(t) for t in coords]
        triples.append((x*x,y*y,w*w,2*x*y,2*x*w,2*y*w,ids.count(0)))
    require(len(triples)==37**3,"ordered triples")
    print("Mixed triples: least absolute first-coordinate sum =",min_mixed)

    cert = json.loads((ROOT/"menus_exact.json").read_text(encoding="utf8"))
    require(z==[tuple(map(F,u)) for u in cert["directions"]],"direction order")
    done = 0
    for name in ["common","varying"]:
        menu = cert[name]
        for test in menu["tests"]:
            rows = [(tuple(map(F,a)),F(b)) for no,(_,a,b) in enumerate(menu["portfolios"],1)
                    if no!=test["delete"]]
            col = list(map(F,test["p"]))
            theta = list(map(F,test["theta"]))
            require(len(theta)==len(rows) and len(col)==9 and sum(col)==sum(theta)==1
                    and min(col+theta)>=0,"certificate probabilities")
            goal = F(test["value"])
            h = F(test["score"])
            require(goal==h/5 and (h==1 if not test["delete"] else h<1),"values")
            # Construct the coupling with ordinary and exceptional triples.
            counts = [[F(0)]*37 for _ in xs]
            pay = [F(0)]*len(rows)
            for k,t in enumerate(col):
                for si in [3+2*k,4+2*k]:
                    for a in (0,1,si):
                        for cnt in counts:
                            cnt[a]+=p*t/30
                for a in [2,3+2*k,4+2*k]:
                    for cnt in counts:
                        cnt[a]+=p*(1-t)/30
                for r,(a,b) in enumerate(rows):
                    pay[r] += p*t*dot(a,z[k])**2/(5*b)
            for j in range(21,37):
                require(all(sum(x)==0 for x in zip(*(row[j] for row in xs))),"added triple")
                for cnt in counts:
                    cnt[j] += mass[j]
            require(all(cnt==mass for cnt in counts),"primal marginals")
            require(max(pay)==p*goal,"primal attainable value")
            pairs = [(0,0),(1,1),(2,2),(0,1),(0,2),(1,2)]
            coeff = [sum(t*a[i]*a[j]/b for t,(a,b) in zip(theta,rows)) for i,j in pairs]
            # The factor 25 accounts for the factor 5 on every coordinate.
            vect = coeff+[-25*h]
            den = lcm(*(x.denominator for x in vect))
            iv = tuple(int(v*den) for v in vect)
            require(min(dot(iv,row) for row in triples)>=0,"pointwise dual inequality")
            require(h*mass[0]*3==p*goal,"dual expectation")
            done+=1
    require(done==13,"game count")
    print("Verified",done,"values on",len(triples),"ordered triples each,",
          done*len(triples),"exact dual inequalities.")


if __name__ == "__main__":
    bounds()
    moment_levels()
    example()
