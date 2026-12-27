"""Reconstruct the certificates from Section 6 and Appendix A of the article.

Uses Cramer's rule and exact fractions, with no imported optimisation or
certificate code. The stored JSON is read only after every game has been
solved. For the last deletion a simpler second dual solution is used.
"""
from fractions import Fraction as F
from itertools import permutations
from pathlib import Path
import json

ROOT = Path(__file__).resolve().parent
ACTIVE = [
    ("2345","2468","23456","12468"),
    ("1345","2479","3456","2479"),
    ("1245","3569","2456","3569"),
    ("1235","3578","2356","3578"),
    ("1234","2578","2346","2578"),
]


def check(flag,message):
    if not flag:
        raise ArithmeticError(message)


def det(matrix):
    n=len(matrix)
    total=F(0)
    for p in permutations(range(n)):
        term=F(1)
        for i,j in enumerate(p):
            term*=matrix[i][j]
            if sum(t>j for t in p[:i])%2:
                term=-term
        total+=term
    return total


def probability(matrix,labels):
    # Replace a column by ones for each Cramer numerator.
    raw=[]
    for j in range(len(matrix)):
        raw.append(det([[F(1) if i==j else x for i,x in enumerate(row)]
                        for row in matrix]))
    normal=sum(raw)
    check(normal and det(matrix) and all(t/normal>0 for t in raw),"basis")
    return {i:t/normal for i,t in zip(labels,raw)}


def data(size):
    l,u=F(999,1000),F(201,200)
    y=[(1,0),(0,1),(0,-1),(-F(4,5),F(3,5)),(-F(4,5),-F(3,5))]
    if size==6:
        y=[(l*x,l*z) for x,z in y]+[(u,0)]
    # The nine columns are evaluated as linear forms in y.
    table={}
    for i,(x,z) in enumerate(y,1):
        x,z=F(x),F(z)
        a,b=x+z,x-z
        v=(1,a,b,(3+4*a)/5,(3-4*a)/5,(3+4*b)/5,(3-4*b)/5,
           (3*a+4*b)/5,(3*a-4*b)/5)
        den=(1+2*(x*x+z*z))/3
        for j,t in enumerate(v,1):
            table[i,j]=t*t/den
    return y,table


def audit(size,deletion):
    y,pay=data(size)
    theta5=dict(enumerate([F(5,18),F(3,16),F(3,16),F(25,144),F(25,144)],1))
    if deletion==0 and size==5:
        p,theta={1:F(1)},theta5
    elif deletion==0:
        l,u=F(999,1000),F(201,200)
        h=(1-l*l)/(u*u-l*l)
        j=F(25,36)*(1-1/(2*l*l)+h*(u/l-1))
        k=1/(2*l*l)-F(9,25)*j
        coeff=(4*j/5-h*u/l,k/2,k/2,j/2,j/2,h)
        theta={i:t*(1+2*(x*x+z*z))/3 for i,(t,(x,z)) in enumerate(zip(coeff,y),1)}
        p={1:F(1,3),2:F(1,3),3:F(1,3)}
    elif deletion==6:
        p,theta={2:F(1,2),3:F(1,2)},theta5
    else:
        start=0 if size==5 else 2
        rows,cols=(list(map(int,s)) for s in ACTIVE[deletion-1][start:start+2])
        block=[[pay[i,j] for j in cols] for i in rows]
        p=probability(block,cols)
        theta=probability(list(zip(*block)),rows)
    for prob in (theta,p):
        check(min(prob.values())>=0 and sum(prob.values())==1,"probability")
    check(deletion not in theta,"deleted row")
    lo=min(sum(t*pay[i,j] for i,t in theta.items()) for j in range(1,10))
    hi=max(sum(t*pay[i,j] for j,t in p.items()) for i in range(1,size+1) if i!=deletion)
    check(lo==hi,"payoff")
    q=[[F(0)]*3 for _ in range(3)]
    for i,t in theta.items():
        x,z=y[i-1]
        a=(1,F(x),F(z))
        for j in range(3):
            for k in range(3):
                q[j][k]+=t*pay[i,1]*a[j]*a[k]
    for i in range(3):
        q[i][i]-=F(1,5) if i==0 else F(1,10)
    minors=[det([row[:j] for row in q[:j]]) for j in [1,2,3]]
    check(min(minors)>0,"metric bound")
    return lo/5,minors


def main():
    ans={(n,k):audit(n,k) for n in (5,6) for k in range(n+1)}
    margins=[min(t[i] for value,t in ans.values()) for i in range(3)]
    print("Minimum leading minors:",*[str(z) for z in margins])
    check(margins == [F(4480842707740127,5613253888767365),
                      F(2807,129600), F(3983,486000)], "printed exact minors")
    check(margins[0]>F(79,100) and margins[1]>F(1,50) and margins[2]>F(1,125),
          "rounded lower bounds")
    cert=json.loads((ROOT/"menus_exact.json").read_text(encoding="utf8"))
    other=json.loads((ROOT/"relative_example.json").read_text(encoding="utf8"))
    for (size,idx),(value,m) in ans.items():
        key="common" if size==5 else "varying"
        check(value==F(cert[key]["tests"][idx]["value"]),"21-state value")
        check(value/(9*F(3511,375))==F(other[key]["tests"][idx]["value"]),
              "25-state value")
    print("All 26 values agree with the separate support search.")


if __name__=="__main__":
    main()
