"""Rational checks on the example, local expansion and separation bounds.

These are consistency checks. The continuum and limiting claims are proved
in the text, including the conditions for using the expansion.
"""
from fractions import Fraction as F


def check(ok, data):
    if not ok:
        raise ArithmeticError(data)


def ball(d, k):
    # Integrate t^k against d t^(d-1) dt on [0,1].
    return F(d,d+k)


def radial(d, k):
    return ball(d,k) - 2*ball(d,k+1) + ball(d,k+2)


def main():
    masses = [(F(1,6),9,F(1,5)), (F(1,6),-6,0),
              (F(1,2),3,F(1,3)), (F(1,6),0,0)]
    check(sum(p for p,_,_ in masses)==1, "law")
    mean=sum(p*m for p,m,_ in masses)
    across=sum(p*var for p,_,var in masses)
    along=across+sum(p*(m-mean)**2 for p,m,_ in masses)
    check((mean,along,across)==(2,F(101,5),F(1,5)), "covariance")
    total=F(1,2)*radial(3,0)/3
    independent=3*along
    check((total,total/9,total/independent)==(F(1,60),F(1,540),F(1,3636)), "normalisation")
    print("Book mean, axial and transverse variances:",mean,along,across)
    print("Sum, average, relative to independence:",total,total/9,total/independent)

    for d in range(2,129):
        # Twice the mixed fourth moment is the fourth moment of the
        # quadratic form for traceless H of squared Frobenius norm one.
        slope=F(1,d)-F(2,d*(d+2))
        check(slope==F(1,d+2), d)
        kappa=d*d*slope*radial(d,-1)/radial(d,0)
        check(kappa==F(d*d,d-1), d)
        check(kappa*F(d,d-1)==F(d**3,(d-1)**2),d)
        q=F(2,1+d)
        check(q*radial(d,0)/d==F(4,(1+d)*d*(d+1)*(d+2)),d)
    # Worst values in the two intervals for the radial correction.
    check(F(2,(1+2**2)**2)==F(2,25), "inner")
    check(F(2,1)/(1+F(1,4))**2>1, "outer")
    for n in range(3,65):
        for s in range(1,n):
            for h in range(s+1):
                check(h*(n-1)-(s-h)==n*h-s!=0,(n,s,h))
    print("Uniform-ball constants d=2..128, radial bounds, partial sums n=3..64.")


if __name__=="__main__":
    main()
