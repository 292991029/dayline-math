"""Exact certificates for the 21- and 25-point examples in the JAP revision.

Only the standard library is needed. By default this script reconstructs
and checks the stored certificates with exact rational arithmetic. To
recompute the saddle points by a finite support search use --rebuild.
"""
from fractions import Fraction as F
from itertools import combinations, product
import json
from pathlib import Path
import sys


ROOT = Path(__file__).resolve().parent
OUT = ROOT / "menus_exact.json"
ZERO, ONE = F(0), F(1)
ORIGIN = (ZERO,)*3
E = (ONE,ZERO,ZERO)
Q = F(1,5)


def check(statement, message):
    if not statement:
        raise ArithmeticError(message)


def lin(a,x,b,y):
    return tuple(a*i+b*j for i,j in zip(x,y))


def dot(x,y):
    return sum((i*j for i,j in zip(x,y)), ZERO)


def matvec(a,b):
    return tuple(dot(row,b) for row in a)


def ortho_product(a,b):
    return a[0]*b[0] + (a[1]*b[1]+a[2]*b[2])/2


def solve(a,b):
    """Exact square system. Singular choices are skipped by the search."""
    n = len(a)
    m = [[F(x) for x in r]+[F(t)] for r,t in zip(a,b)]
    for j in range(n):
        pivot = next((i for i in range(j,n) if m[i][j]), None)
        if pivot is None:
            return None
        m[j],m[pivot] = m[pivot],m[j]
        den = m[j][j]
        for k in range(j,n+1):
            m[j][k] /= den
        for i in range(n):
            if i != j and m[i][j]:
                c=m[i][j]
                for k in range(j,n+1):
                    m[i][k] -= c*m[j][k]
    return tuple(r[-1] for r in m)


def directions():
    basis = (E,(ZERO,ONE,ONE),(ZERO,ONE,-ONE))
    z = list(basis)
    for a,b in combinations(basis,2):
        for sign in [1,-1]:
            z.append(lin(F(3,5),a,F(4*sign,5),b))
    check(len(set(z))==9 and all(ortho_product(y,y)==1 for y in z),"directions")
    return z


def menus():
    circle=[(ONE,ZERO),(ZERO,ONE),(ZERO,-ONE),
            (-F(4,5),F(3,5)),(-F(4,5),-F(3,5))]
    for name, radii in [("common",[ONE]*5),
                        ("varying",[F(999,1000)]*5+[F(201,200)])]:
        items=[]
        for (x,y),r in zip(circle+[circle[0]],radii):
            a,b=r*x,r*y
            cap=(1+2*(a*a+b*b))/3
            w=(F(1,3)+a/6,F(1,3)+b/6,F(1,3)-(a+b)/6)
            check(min(w)>0 and sum(w)==1 and abs(cap-1)<F(1,100),"portfolio")
            check((6*w[0]-2,6*w[1]-2)==(a,b),"coordinates")
            items.append((w,(ONE,a,b),cap))
        yield name,items


def saddle(game):
    """Enumerate pairs of basic primal and dual supports until verified."""
    nr,nc=len(game),len(game[0])
    for k in range(1,min(nr,nc)+1):
        for rows in combinations(range(nr),k):
            for cols in combinations(range(nc),k):
                b=[[game[i][j] for j in cols] for i in rows]
                def system(m):
                    return solve([list(row)+[-1] for row in m]+[[1]*k+[0]], [0]*k+[1])
                p=system(b)
                if p is None or min(p)<0:
                    continue
                x=[ZERO]*nc
                for j,t in zip(cols,p): x[j]=t
                if max(matvec(game,x))>p[-1]:
                    continue
                y=system(zip(*b))
                if y is None or min(y)<0 or y[-1]!=p[-1]:
                    continue
                dual=[ZERO]*nr
                for i,t in zip(rows,y): dual[i]=t
                if min(matvec(zip(*game),dual))>=p[-1]:
                    return x,dual,p[-1]
    raise ArithmeticError("No certified saddle found")


def table(items,z):
    return [[dot(a,y)**2/cap for y in z] for _,a,cap in items]


def rebuild():
    result={"directions":directions()}
    for name,items in menus():
        tests=[]
        for j in range(len(items)+1):
            left=[x for i,x in enumerate(items,1) if i!=j]
            p,theta,value=saddle(table(left,result["directions"]))
            tests.append(dict(delete=j,p=p,theta=theta,score=value,value=Q*value))
        result[name]=dict(portfolios=items,tests=tests)
    OUT.write_text(json.dumps(result,indent=2,default=str)+"\n",encoding="utf8")


def audit():
    z=directions()
    points=[lin(9,E,0,E),lin(-6,E,0,E),ORIGIN]
    points.extend(lin(3,E,sign,y) for y in z for sign in [1,-1])
    probs=[Q/3,Q/3,F(4,15)]+[F(1,30)]*18
    check(len(set(points))==21 and sum(probs)==1,"book probabilities")
    check(matvec(zip(*points),probs)==(2,0,0),"mean")
    # Every ordered triple is checked. Group identical (sum,A-count) pairs
    # only after enumerating them, to avoid repeated rational operations.
    triples={}
    for ix in product(range(21),repeat=3):
        s=lin(-6,E,1,tuple(sum(col) for col in zip(*(points[i] for i in ix))))
        key=(s,ix.count(0))
        triples[key]=triples.get(key,0)+1
    check(sum(triples.values())==21**3,"ordered triples")
    print("Ordered triples checked for each dual:",21**3)
    cert=json.loads(OUT.read_text(encoding="utf8"))
    check([tuple(map(F,x)) for x in cert["directions"]]==z,"stored directions")
    for name,items in menus():
        rows=cert[name]["tests"]
        stored=[(tuple(map(F,w)),tuple(map(F,a)),F(b))
                for w,a,b in cert[name]["portfolios"]]
        check(items==stored,"portfolios")
        check([r["delete"] for r in rows]==list(range(len(items)+1)),"test list")
        for r in rows:
            j=r["delete"]
            left=[x for i,x in enumerate(items,1) if i!=j]
            p,theta,h=tuple(map(F,r["p"])),tuple(map(F,r["theta"])),F(r["score"])
            check(len(p)==9 and len(theta)==len(left),"dimensions")
            check(sum(p)==sum(theta)==1 and min(p+theta)>=0,"simplex")
            check(Q*h==F(r["value"]) and (h==1 if not j else 0<=h<1),"score")
            # Primal. Triples (A,B,C+/-) and (O,C+,C-) with uniform
            # permutations. These integrated counts specify all marginals.
            counts=[ZERO]*21
            pay=[ZERO]*len(left)
            mass=ZERO
            for l,t in enumerate(p):
                plus,minus=3+2*l,4+2*l
                for ids,weight in [((0,1,plus),Q*t/2),((0,1,minus),Q*t/2),
                                   ((2,plus,minus),Q*(1-t)/2)]:
                    mass+=weight
                    for i in ids: counts[i]+=weight
                    s=lin(-6,E,1,tuple(sum(col) for col in zip(*(points[i] for i in ids))))
                    for idx,(_,a,cap) in enumerate(left):
                        pay[idx]+=weight*dot(s,a)**2/cap
            check(mass==1 and counts==[3*t for t in probs],"marginals")
            check(max(pay)==Q*h,"upper bound")
            # Dual. Check a pointwise inequality for all triples, with no
            # restrictions on matching, symmetry, or independence.
            for (s,num_a),multiplicity in triples.items():
                if not num_a:  # left side is a sum of nonnegative terms
                    continue
                value=sum(t*dot(s,item[1])**2/item[2] for item,t in zip(left,theta))
                check(value>=num_a*h,"lower bound for unrestricted triples")
            print(name, "delete",j,"value",str(Q*h),f"{float(Q*h):.12f}")




def full_row_weights(name,items):
    """Independent evaluation of the two formulae in the paper."""
    if name=="common":
        return [F(5,18),F(3,16),F(3,16),F(25,144),F(25,144)]
    lower,upper=F(999,1000),F(201,200)
    h=(1-lower**2)/(upper**2-lower**2)
    j=F(25,36)*(1-1/(2*lower**2)+h*(upper/lower-1))
    k=1/(2*lower**2)-9*j/25
    weights=[4*j/5-h*upper/lower,k/2,k/2,j/2,j/2,h]
    return [a*b for a,(_,_,b) in zip(weights,items)]


def leading_minors(a):
    x,y,z=a[0]
    u,v=a[1][1:]
    w=a[2][2]
    return (x,x*u-y*y,x*u*w+2*y*z*v-x*v*v-u*z*z-w*y*y)


def certify_loss(items):
    """Bound every -lambda_min by rational Sylvester tests in a
    congruent basis. No floating-point eigenvalue routine is needed."""
    matrix=[]
    vec=[(a,b) for _,a,b in items]
    for a,b in vec:
        ua=(a[0],2*a[1],2*a[2])
        matrix.append([dot(ua,c)**2/(9*b*d) for c,d in vec])
    pairs=[]
    scale=10**12
    for i in range(6):
        dual=solve(matrix,[int(i==j) for j in range(6)])
        check(dual is not None,"matrix basis")
        B=[[sum(t*a[j]*a[k]/(3*b) for t,(a,b) in zip(dual,vec))
            for k in range(3)] for j in range(3)]
        def above(z):
            test=[[x+(F(z,scale*(1+(j>0))) if j==k else 0)
                   for k,x in enumerate(row)] for j,row in enumerate(B)]
            return min(leading_minors(test))>0
        lo,hi=0,scale
        check(not above(lo),"positive spectral shift")
        while not above(hi):
            hi*=2
        while hi-lo>1:
            mid=(lo+hi)//2
            if above(mid):
                hi=mid
            else:
                lo=mid
        pairs.append([F(lo,scale),F(hi,scale)])
    bounds=[sum(x) for x in zip(*pairs)]
    rho=[x/(1+x) for x in bounds]
    check(F(99736841827,10**11)<rho[0]<rho[1]<F(99736841828,10**11),
          "sharp ratio interval")
    return dict(negative_min_eigenvalue=pairs,dual_sum=bounds,rho=rho)


def relative_audit():
    """A different, 25-state law. Check independent variances and every
    triple used in the certificates for both full lists and each deletion.
    """
    z=directions()
    centered=[lin(7,E,0,E),lin(-8,E,0,E),lin(-2,E,0,E)]
    centered.extend(lin(1,E,sign,y) for y in z for sign in [1,-1])
    basic=[Q/3,Q/3,F(4,15)]+[F(1,30)]*18
    coords=[tuple(ortho_product(v,u) for u in z[:3]) for v in centered]
    for v,a in zip(centered,coords):
        check(matvec(zip(*z[:3]),a)==v,"orthogonal coordinates")
    def second(samples,probs,i,j):
        return sum(row[i]*row[j]*p for row,p in zip(samples,probs))
    diag=[second(coords,basic,i,i) for i in range(3)]
    check(diag==[F(3511,375),F(75,375),F(89,375)],"original covariance")
    for i,j in combinations(range(3),2):
        check(second(coords,basic,i,j)==0,"diagonal")
    scale=20
    ratios=[(diag[0]-s)/(2*scale**2) for s in diag[1:]]
    p=1/(1+sum(ratios))
    mass=[p*t for t in basic]
    for j in range(2):
        u=z[j+1]
        a=p*ratios[j]
        centered.extend([lin(2*scale,u,0,u),lin(-scale,u,0,u)])
        mass.extend([a/3,2*a/3])
        check(lin(2*scale,u,-2*scale,u)==ORIGIN,"filler zero sum")
    check(len(centered)==25 and len(set(centered))==25,"support")
    check(min(mass)>0 and sum(mass)==1 and matvec(zip(*centered),mass)==ORIGIN,
          "mean and probabilities")
    sigma=p*diag[0]
    for i in range(3):
        for j in range(3):
            check(second(centered,mass,i,j)==(sigma*(1+(i>0)) if i==j else 0),
                  "equalisation")
    # For all 25^3 ordered triples the aggregate D-energy pays at least
    # the number of A states, regardless of the probability assigned.
    n=0
    with_a=set()
    for ix in product(range(len(centered)),repeat=3):
        s=tuple(sum(col) for col in zip(*(centered[i] for i in ix)))
        check(ortho_product(s,s)>=ix.count(0),"energy bound")
        if 0 in ix:
            with_a.add((s,ix.count(0)))
        n+=1
    check(n==15625,"size")
    paper=F(25,10533)
    check(p*Q/(9*sigma)==paper,"relative value")
    cert=json.loads(OUT.read_text(encoding="utf8"))
    ans=dict(ordered_triples=n,p=p,base_covariance=diag,
             independent_multiplier=9*sigma,threshold=paper,states=[])
    for x,t in zip(centered,mass):
        a,b,c=x
        book=(a+4*b-2*c,a-2*b+4*c,a-2*b-2*c)
        ans["states"].append(dict(book=book,probability=t))
    all_bounds=[]
    for name,items in menus():
        row=cert[name]["tests"][0]
        theta=[F(v) for v in row["theta"]]
        check(theta==full_row_weights(name,items),"closed form row weights")
        for w,a,b in items:
            independent=3*sum(t*dot(a,v)**2 for t,v in zip(mass,centered))
            actual=3*sum(r["probability"]*dot(w,r["book"])**2 for r in ans["states"])
            check(independent==actual==9*sigma*b,"independent budget")
        for i,j in product(range(3),repeat=2):
            dij=sum(t*a[i]*a[j]/b for t,(_,a,b) in zip(theta,items))
            check(dij==(F(1,1+int(i>0)) if i==j else 0),"dual identity D")
        results=[]
        for case in cert[name]["tests"]:
            j=case["delete"]
            kept=[item for i,item in enumerate(items,1) if i!=j]
            weights=[F(w)/cap for w,(_,a,cap) in zip(case["theta"],kept)]
            score=F(case["score"])
            mat=[[sum(t*a[i]*a[k] for t,(_,a,_) in zip(weights,kept))
                 for k in range(3)] for i in range(3)]
            # Sylvester criterion for the lower bound D/5, as well as
            # a direct pointwise check of the unrestricted 25-state dual.
            shifted=[[x-(F(1,5+5*(i>0)) if i==k else 0)
                      for k,x in enumerate(r)] for i,r in enumerate(mat)]
            minors=leading_minors(shifted)
            check(min(minors)>0 and score<=1,"deletion metric")
            for s,count in with_a:
                check(dot(s,matvec(mat,s))>=score*count,"25-state pointwise dual")
            # Primal is the 21-state optimiser already checked, scaled
            # by p, plus each new zero-sum row with its prescribed mass.
            value=p*F(case["value"])/(9*sigma)
            check(value==p*Q*score/(9*sigma),"matching upper and lower bounds")
            check(value<paper if j else value==paper,"strict deletion")
            results.append(dict(delete=j,value=value,leading_minors=minors))
            if j:
                all_bounds.append(value)
        ans[name]=dict(tests=results)
        if name=="varying":
            ans[name]["universal"]=certify_loss(items)
    largest=max(all_bounds)
    check(largest==F(24950025,10518963022)<F(949,400000)<paper,"separating level")
    ans["largest_deletion_value"]=largest
    return ans


if __name__=="__main__":
    if "--rebuild" in sys.argv:
        rebuild()
    audit()
    relative=relative_audit()
    serial=json.dumps(relative,indent=2,default=str)+"\n"
    path=ROOT/'relative_example.json'
    if "--rebuild" in sys.argv:
        path.write_text(serial,encoding='utf8')
    check(path.read_text(encoding='utf8')==serial,'relative table')
    print('25-state relative threshold:',relative['threshold'],
          'ordered triples:',relative['ordered_triples'])
