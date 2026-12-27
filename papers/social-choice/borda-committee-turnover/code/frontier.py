"""Exact Borda feasibility and all four parameter thresholds. Pure Python 3.10+."""
from collections import Counter
from dataclasses import dataclass
from transfers import ring_rows
from math import isqrt

import fixed
import sharp
import tight
from verify import params, check
from sharp import at_offsets, paired, block_orders


def ceildiv(a,b):
    return -(-a//b)


def _core_limit(n,d,q):
    # Extra seats beyond (q-1)h allowed by the fixed core when d=2q+1.
    return max(0,(2*((n-1)//2)-q)//(d*q))


def minimum_cap(k,n,d):
    """Smallest multiplicity cap at this size. None means no cap suffices."""
    if min(k,n,d)<1:
        raise ValueError('Require positive k,n,d')
    if d<3 or n<2*k+1:
        return None
    q = (d-1)//2
    cost = n if n==2*k+1 and d%2==0 else (d*n+1)%2
    num = d*(n-k-1)-cost
    den = 2*n-1
    if num<den:
        return None
    j = max(2,ceildiv(num,den))
    h = max(ceildiv(k,q),ceildiv(k*((2*j-1)*den-num),j*(j-1)*den))
    if d%2:
        J = _core_limit(n,d,q)
        if q==1:
            if k>J:
                return None
        else:
            h = max(h,ceildiv(k-J,q-1))
    return h


def maximum_seats(h,n,d):
    """Greatest committee size at this cap. Zero means no positive size works."""
    if min(h,n,d)<1:
        raise ValueError('Require positive h,n,d')
    if n<3 or d<3:
        return 0
    q = (d-1)//2
    C = d*(n-1)-(d*n+1)%2
    L = 2*n-1
    j = C//(L+d*h)+1
    a = C-L*(2*j-1)
    root = (a+isqrt(a*a+4*d*L*j*(j-1)*h))//(2*d)
    k = min((n-1)//2,q*h,root)
    if d%2:
        k = min(k,(q-1)*h+_core_limit(n,d,q))
    elif 2*k+1==n:
        t = ceildiv(k,h)
        # Here the even voter correction rises from 1 to n.
        mu_k = (2*t-1)*k-t*(t-1)*h
        if k*(d*(n-k-1)-n)<L*mu_k:
            k -= 1
    return k


def voters(k,h,n):
    if k<1 or h<1 or n<2*k+1:
        raise ValueError('Require positive k,h and n >= 2*k+1')
    h = min(h,k)
    f = n-2*k-1
    t = (k+h-1)//h
    m = t*(k-(t-1)*h)
    w = k-m
    core = (2*t-1)*m+t-2*w+(m-t)%2
    a = t*k*(2*k+1)-(4*k+2*f+1)*w
    p = max(1+int(f<core),ceildiv(a,k*(k+f)))
    R = p*k*(k+f)-a
    if p*(f+1)%2==0 and (f==0 or R<k):
        p += 1
    return 2*t+p


@dataclass
class Profile:
    k: int
    h: int
    p: int

    def __post_init__(self):
        k,h,p = self.k,self.h,self.p
        t,r,m,u,w,_,_,_ = params(k,h)
        self.t,self.r,self.m,self.u,self.w = t,r,m,u,w
        self.d = d = 2*t+p
        assert 2<=p<=2*t
        N = (2*t-p)*k*k+t*k-(4*k+1)*w
        den = p*k+2*w
        f = max(1,ceildiv(N,den))
        if den*f-N<k*((p*(f+1)+1)%2):
            f += 1
        self.f = f
        sig = (p*(f+1)+1)%2
        assert den*f-N>=sig*k
        maximum = p*f-sig
        if N>=k*maximum:
            self.kind = 'blocks'
            self.H = maximum
            self.s = (den*f-N-sig*k)//2
            assert 2*self.s==den*f-N-sig*k and 0<=self.s<=w*f
            self.a2 = p*f-(2*t-p)*k-t+d*w-sig
            self.b2 = (d-4)*k-1-2*f-self.a2
            self.e = self.a2%2
            self.delta = self.b2%2
            assert self.e==(d*(m-1)-t+1)%2
            assert self.delta==(d*(w-1)-t+2)%2
            assert m*self.a2-w*self.b2==2*self.s
            assert 0<=self.a2<(d-4)*w
        else:
            # Choose H with parity opposite p. An odd p is only called for N>0.
            H = max(1,ceildiv(N,k))
            H += (p+H+1)%2
            assert 1<=H<=maximum and H*k>N
            self.H = H
            self.s = w*f
            self.c = (H*k-N)//2
            assert 2*self.c==H*k-N
            if H>=2:
                self.kind = 'prefix'
                assert 0<self.c<k
            else:
                self.kind = 'mix'
                assert f==1 and p%2==0 and 0<self.c<2*k*k
                assert self.c<k*k or p>=4


def prefix_orders(c):
    k,d,t,w,b = c.k,c.d,c.t,c.w,c.c
    if d%2:
        tri,flags = tight.uniform_with_step(k,b)
    else:
        tri,flags = [list(reversed(range(k)))],set(range(k-b,k))
    assert len(flags)==(w+(1-t%2)*k)//2
    if t%2:
        I = flags|set(sorted(set(range(k))-flags)[:w//2])
    else:
        I = set(sorted(flags)[:w])
    L,other = tight.two_levels(k,t,I,flags)
    cols = [other]+tri+list(tight.transfer_pair(k,I))
    cols += paired(k,d-2-len(cols))
    cols.insert(2*t-1,L)
    cols.append(list(range(k)))
    A = ['A'+str(i) for i in range(k)]
    idx = sorted(set(range(k))-I)+sorted(I)
    return [at_offsets(A,[col[i] for i in idx]) for col in cols]


def make(c):
    k,w,d,t,p = c.k,c.w,c.d,c.t,c.p
    F = ['F'+str(i) for i in range(c.f)]
    mixed = c.kind=='mix'
    if mixed:
        extra_swap,rest = divmod(c.c,k*k)
        shift,b = divmod(rest,k)
        old,new = [tight.tight_side(k,t,w,d,shift,b,side) for side in (False,True)]
        A,B = [[g+str(i) for i in range(k)] for g in 'AB']
        av = [at_offsets(A,col) for col in old[:-1]]
        bv = [at_offsets(B,col)[::-1] for col in new[:-1]]
        end = at_offsets(A+B,old[-1]+[2*k-1-x for x in new[-1]])
    else:
        av = block_orders(c) if c.kind=='blocks' else prefix_orders(c)
        bv = [sharp.dual(row) for row in av]
    reg = 2*t-2
    rev = min(p,(d-3)//2)
    ballots = [av[i]+['D']+bv[i]+(F[::-1] if i<rev else F) for i in range(reg)]
    # U and L use reverse orders for the peripheral and auxiliary candidates.
    lrow = av[reg+1]
    v,l = divmod(c.s,w)
    before = c.f-v-int(l>0)
    ext = lrow[-w:]
    tail = F[:before]+ext[:l]+F[before:before+int(l>0)]+ext[l:]+F[c.f-v:]
    J = bv[reg+1][:w]
    ids = iter(J)
    head = [next(ids) if name[0]=='A' else name for name in reversed(tail)]
    ballots.append(head+av[reg]+['D']+bv[reg+1][w:])
    ballots.append(lrow[:-w]+['D']+bv[reg]+tail)

    # For the partial step the final E order is the one prescribing the prefix.
    # If f=1 the two movements use different votes and the two B orders swap.
    left = c.H
    jA,jB = -1,-1
    if c.kind=='prefix':
        jA = d-1
        jB = d-1 if c.f>=2 else d-2
        bv[jB],bv[jA] = bv[jA],bv[jB]
    elif mixed:
        ballots.append(end+F+['D'])
    E = []
    for i in reversed(range(2*t,d-int(mixed))):
        count = min(left,c.f)
        left -= count
        a,b = av[i],bv[i]
        hi,lo = int(i==jB),int(i==jA)
        assert hi+lo<=count
        if hi:
            b = b[:k-c.c]+F[:1]+b[k-c.c:]
        if lo:
            a = a[:c.c]+F[count-1:count]+a[c.c:]
        if mixed and extra_swap and count==0:
            E.append(a+b+F+['D'])
            extra_swap -= 1
        else:
            E.append(b+F[hi:count-lo]+a+F[count:]+['D'])
    assert left==0 and (not mixed or extra_swap==0)
    return ballots+E[::-1]


def candidates(k,h,d):
    """Fewest names for exactly d votes, or None if no field can work."""
    if min(k,h,d)<1:
        raise ValueError('Require positive k,h,d')
    h = min(k,h)
    t = (k+h-1)//h
    p = d-2*t
    if p<=0:
        return None
    m = t*(k-(t-1)*h)
    w = k-m
    N = (2*t-p)*k*k+t*k-(4*k+1)*w
    den = p*k+2*w
    f = max(0,ceildiv(N,den))
    if p==1:
        f = max(f,(2*t-1)*m+t-2*w+(m-t)%2)
    R = den*f-N
    if not f:
        if d%2==0 and R<k*(2*k+1):
            f = 1
    elif p*(f+1)%2==0 and R<k:
        f += 1
    return 2*k+1+f


def feasible(k,h,n,d):
    """The exact four-parameter decision, including parity gaps at n=2*k+1."""
    lower = candidates(k,h,d)
    return lower is not None and n>=lower


def construct_exact(k,h,n,d):
    """Construct the requested sizes. Return None for infeasible parameters."""
    n0 = candidates(k,h,d)
    if n0 is None or n<n0:
        return None
    h = min(h,k)
    t = (k+h-1)//h
    p = d-2*t
    if n0==2*k+1:
        rows = tight.tight(k,h) if d%2 else tight.even_tight(k,h)
    elif p==1:
        rows = sharp.construct(k,h)
    elif k%h==0:
        rows = fixed.construct_fixed(k,h,n0,use_p=min(p,2*t))
    else:
        rows = make(Profile(k,h,p))
    assert len(rows[0])==n0 and d>=len(rows) and (d-len(rows))%2==0
    if n>n0:
        extra = ['Z'+str(i) for i in range(n-n0)]
        rows = [list(v)+extra for v in rows]
    # Add reverse pairs after padding. Deleting D leaves another reverse pair.
    for _ in range((d-len(rows))//2):
        rows.extend([rows[0][:],rows[0][::-1]])
    return rows


def construct(k,h,n):
    return construct_exact(k,h,n,voters(k,h,n))


def test_ring(limit):
    count = 0
    for n in range(1,limit+1):
        for m in range(1,n+1):
            for s in range(0,m*n+1,n if n%2 else n//2):
                rows = ring_rows(n,m,s)
                costs = [cost for cost,mark,row in rows]
                assert sum(costs)==s and max(costs)-min(costs)<=1
                partial = [mark for cost,mark,row in rows if mark not in (0,m)]
                assert partial==([s%m] if s%m else [])
                count += 1
    return count


def test_formula(limit):
    count = 0
    for k in range(1,limit+1):
        for h in range(1,k+2):
            d0,n0 = sharp.minimum(k,h)
            fs = set(range(min(2*k,n0-2*k+1)))|{0,1,2,n0-2*k-2,n0-2*k-1,n0-2*k,n0+1,3*n0}
            prev = None
            for f in sorted(fs):
                if f<0:
                    continue
                n = 2*k+1+f
                d = voters(k,h,n)
                assert (d==d0)==(n>=n0)
                if k%min(h,k)==0:
                    assert d==fixed.voters(k,h,n)
                if f==0:
                    assert d==tight.cutoff(k,h)
                assert prev is None or prev>=d
                prev = d
                count += 1
    return count


def check_transitions(limit):
    hist = Counter()
    for k in range(3,limit+1):
        for h in range(2,k):
            if k%h==0:
                continue
            t = (k+h-1)//h
            last = sharp.minimum(k,h)[1]-2*k-1
            for p in range(2,tight.cutoff(k,h)-2*t):
                if last<=1:
                    break
                if voters(k,h,2*k+last)>2*t+p:
                    continue
                c = Profile(k,h,p)
                f = c.f
                assert f<last and voters(k,h,2*k+1+f)==2*t+p
                assert voters(k,h,2*k+f)>2*t+p
                rows = make(c)
                assert check(rows,k,h,voters=c.d)==2*k+1+f
                last = f
                hist[c.kind] += 1
    return hist


def check_small(limit):
    """All small integer triples through the first plateau, with two extra names."""
    count = 0
    for k in range(1,limit+1):
        for h in range(1,k+2):
            _,n0 = sharp.minimum(k,h)
            for n in range(2*k+1,n0+3):
                d = voters(k,h,n)
                rows = construct(k,h,n)
                assert check(rows,k,h,voters=d)==n
                count += 1
    return count


def check_inverses(limit):
    """Every positive seat count, cap, and voter count in the stated box."""
    count = 0
    for n in range(1,limit+1):
        for d in range(1,limit+1):
            top = (n-1)//2
            hs = [minimum_cap(k,n,d) for k in range(1,top+2)]
            ks = [maximum_seats(h,n,d) for h in range(1,top+2)]
            for h,maximum in enumerate(ks,1):
                for k,minimum in enumerate(hs,1):
                    actual = feasible(k,h,n,d)
                    assert actual==(k<=maximum)==(minimum is not None and h>=minimum),(
                        k,h,n,d,minimum,maximum,actual)
                    count += 1
    return count


def check_spectrum(limit):
    """Both directions of the formula, all cutoffs, and individual witnesses."""
    hist = Counter()
    for k in range(1,limit+1):
        for h in range(1,k+2):
            t = (k+h-1)//h
            d0,n0 = sharp.minimum(k,h)
            odd,even = tight.cutoff(k,h),tight.even_cutoff(k,h)
            assert even-odd in (1,3)
            assert candidates(k,h,2*t) is None and candidates(k,h,d0)==n0
            for d in range(2*t+1,4*t+7):
                n = candidates(k,h,d)
                assert feasible(k,h,n,d) and not feasible(k,h,n-1,d)
                rows = construct_exact(k,h,n,d)
                assert check(rows,k,h,voters=d)==n
                assert n<=2*k+2 or voters(k,h,n-1)>d
                assert (n==2*k+1)==(d>=(even if d%2==0 else odd))
                assert voters(k,h,n)<=d
                hist[('odd' if d%2 else 'even',n==2*k+1)] += 1
            # Verify the gap closes for one extra name; reverse pairs with padding.
            for n,d in [(2*k+2,odd+1),(n0+2,even+4)]:
                rows = construct_exact(k,h,n,d)
                assert check(rows,k,h,voters=d)==n
    return hist


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    from argparse import ArgumentParser
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--limit',type=int,default=40)
    parser.add_argument('--ring',type=int,default=30)
    parser.add_argument('--compare',type=int,default=80)
    parser.add_argument('--small',type=int,default=10)
    parser.add_argument('--spectrum',type=int,default=12)
    parser.add_argument('--inverses',type=int,default=20)
    parser.add_argument('--votes',type=int,help='With --example, request exactly this many voters.')
    parser.add_argument('--example',nargs=3,metavar=('K','H','N'),type=int)
    args = parser.parse_args()
    if args.example:
        k,h,n = args.example
        d = args.votes if args.votes is not None else voters(k,h,n)
        rows = construct_exact(k,h,n,d)
        if rows is None:
            print('Infeasible. Minimum n at d =',d,'is',candidates(k,h,d))
        else:
            print('d, n =',(d,n))
            for row in rows:
                print(' '.join(row))
            check(rows,k,h,True,voters=d)
    else:
        if args.votes is not None:
            parser.error('--votes requires --example')
        print('Inverse formula checks:',check_inverses(args.inverses),flush=True)
        counts = check_spectrum(args.spectrum)
        print('Exact field minima checked:',sum(counts.values()),dict(counts),flush=True)
        print('Four-column cases:',test_ring(args.ring),flush=True)
        print('Formula consistency checks:',test_formula(args.compare),flush=True)
        print('Small profiles:',check_small(args.small),flush=True)
        hist = check_transitions(args.limit)
        print('Additional transitions:',sum(hist.values()),dict(hist))
