"""Rational enclosures for the four displayed rows of Supplement B and 2 Lambda.

This check needs only Python's standard library. It uses exact interval
arithmetic. The trial points for bisection need not be accurate. Endpoints
are certified by inequalities. No calls to gamma, beta, or normal CDF.
"""
from dataclasses import dataclass
from fractions import Fraction as Q
from math import isqrt


def check(test, note):
    if not test:
        raise ValueError(note)


@dataclass(frozen=True)
class I:
    lo: Q
    hi: Q

    def __post_init__(self):
        check(self.lo<=self.hi, "empty interval")

    def __add__(self, other):
        other = interval(other)
        return I(self.lo+other.lo, self.hi+other.hi)

    __radd__ = __add__

    def __neg__(self):
        return I(-self.hi, -self.lo)

    def __sub__(self, other):
        return self+(-other)

    def __rsub__(self, other):
        return (-self)+other

    def __mul__(self, other):
        other = interval(other)
        p = [x*y for x in (self.lo,self.hi) for y in (other.lo,other.hi)]
        return I(min(p),max(p))

    __rmul__ = __mul__

    def inverse(self):
        check(self.lo>0, "positive denominator required")
        return I(Q(1)/self.hi,Q(1)/self.lo)

    def __truediv__(self, other):
        return self*interval(other).inverse()

    def __rtruediv__(self, other):
        return other*self.inverse()

    def outward(self, digits=12):
        scale = 10**digits
        def fmt(n):
            return f"{n//scale}.{n%scale:0{digits}d}"
        check(self.lo>0, "positive display only")
        return [fmt((self.lo*scale)//1),fmt(-((-self.hi*scale)//1))]

    def rounds_to(self, number):
        half = Q(1,2*10**len(number.split('.')[1]))
        return Q(number)-half<self.lo and self.hi<Q(number)+half


def interval(z):
    if isinstance(z,I):
        return z
    check(isinstance(z,(Q,int)), "exact input required")
    return I(Q(z),Q(z))


def atan_inv(k):
    # An even number of terms gives a lower bound for arctan(1/k).
    u = sum(Q((-1)**j,(2*j+1)*k**(2*j+1)) for j in range(32))
    return I(u, u+Q(1,65*k**65))


PI = 16*atan_inv(5)-4*atan_inv(239)
SCALE = 10**46


def sin_integral(m):
    r = PI/2 if m%2==0 else interval(1)
    for j in range(2+m%2,m+1,2):
        r = r*Q(j-1,j)
    return r


def partial_moments(d,t):
    """Bound integrals of x^(d-2+j)/sqrt(1-x*x), 0 to t, j=0,1,2.

    Use directed integer rounding for each positive coefficient of the
    series at t. After truncation the next coefficient times a geometric
    series dominates the tail for all three integrals.
    """
    check(0<t<1, "interior cutoff")
    u,v = (t*t).as_integer_ratio()
    low = high = SCALE
    sums_lo, sums_hi = [0,0,0],[0,0,0]
    for h in range(2000):
        for j in range(3):
            n = d-1+2*h+j
            sums_lo[j] += low//n
            sums_hi[j] += -((-high)//n)
        p, q = (2*h+1)*u, (2*h+2)*v
        low,high = (low*p)//q, -((-high*p)//q)
        if high * v < 10**8*(v-u):
            tail = -((-high*v)//(v-u))
            break
    else:
        raise ValueError("tail bound not yet small enough")
    return [I(Q(sums_lo[j],SCALE),Q(sums_hi[j]+tail,SCALE))*t**(d-1+j)
            for j in range(3)]


def enclose_root(sign, a, b, increasing):
    """Bracket by endpoint signs, then bisect exactly on rationals."""
    def side(t):
        f = sign(t) if increasing else -sign(t)
        if f.lo>0:
            return 1
        if f.hi<0:
            return -1
        raise ValueError("inconclusive sign, tighten arithmetic")
    check(side(a)==-1 and side(b)==1, "bracket not certified")
    for _ in range(48):
        m = (a+b)/2
        if side(m)<0:
            a = m
        else:
            b = m
    check(side(a)==-1 and side(b)==1, "endpoint signs lost")
    return I(a,b)


def radial(d):
    m0 = sin_integral(d-2)
    a = sin_integral(d-1)/m0
    b = Q(d-1,d)
    score = lambda t:1-2*t/a+t*t/b

    def gap(t):
        z0,z1,z2 = partial_moments(d,t)
        return (z0-2*z1/a+z2/b)-score(t)*(m0+z0)

    # H strictly decreases up to its minimum at b/a. H(1)<0 and E H=0.
    # At the positive root of gap the score must still be positive.
    rho = enclose_root(gap,Q(1,8),Q(19,20),True)
    check((b/a).lo>rho.hi and score(rho.hi).lo>0, "lower branch")
    lam = I(score(rho.hi).lo,score(rho.lo).hi)
    zmin = partial_moments(d,rho.lo)[0].lo
    zmax = partial_moments(d,rho.hi)[0].hi
    c = m0/I(zmin,zmax)
    return [rho,c,lam*2/d,interval(Q(4,d*(d+1)**2*(d+2)))]


def normal_const():
    q = interval(1)/(2*PI)
    def floor_root(t):
        return isqrt((t*SCALE*SCALE)//1)
    return I(Q(floor_root(q.lo),SCALE),Q(1+floor_root(q.hi),SCALE))


def asymptotic():
    # X=Z^2, Z standard normal. Let u>0 solve J(u^2)=lambda.
    # Integrating z^2 and z^4 by parts gives
    # E[(J(X)-lambda)+]=(u^3+u) phi(u)/2 - 2 lambda Q(u).
    factor = normal_const()
    root_value = lambda x:(x**4-2*x*x-1)/4

    def gap(t):
        term = Q(1)
        total = integ = Q(0)
        for j in range(36):
            total += term
            integ += term*t/(2*j+1)
            term *= -t*t/(2*(j+1))
        # For t<=2 the alternating remainder is trapped by the next term.
        phi = factor*I(total,total+term)
        tail = Q(1,2)-factor*I(integ,integ+term*t/73)
        x = root_value(t)
        return (t**3+t)*phi/2-2*x*tail-x

    a = enclose_root(gap,Q(8,5),Q(2),False)
    return 2*I(root_value(a.lo),root_value(a.hi))


def certified():
    # Compare against printed numbers only after constructing enclosures.
    computed = {d:radial(d) for d in (3,5,10,20)}
    limit = asymptotic()
    printed = {
        3:["0.56490","5.71939","0.0267721","0.0166667"],
        5:["0.73096","7.39258","0.0053292","0.0031746"],
        10:["0.86313","8.84069","0.0006199","0.0002755"],
        20:["0.93108","9.61975","0.0000745","0.0000206"],
    }
    check(limit.rounds_to("0.571696"), "limit")
    check(Q("0.571695693347") <= limit.lo <= limit.hi <= Q("0.571695693348"),
          "printed enclosure for the limit")
    out = {}
    for d,row in computed.items():
        for x,num in zip(row,printed[d]):
            check(x.rounds_to(num), (d,num,x.outward()))
        out[d] = dict(zip(["rho","c","sharp","ball"],[x.outward() for x in row]))
    return {"appendix_b":out,"2_Lambda":limit.outward(),"all_roundings_pass":True}


if __name__=="__main__":
    import json
    print(json.dumps(certified(),indent=2))
