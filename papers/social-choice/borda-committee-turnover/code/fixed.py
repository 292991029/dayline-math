"""Fixed candidate counts, initially for h dividing k. Python 3.10+, no -O."""
from verify import check, three_columns, at_offsets, paired
from sharp import minimum
from tight import variable_blocks


def divisible_parameters(k,h,n):
    if k<=0 or h<=0 or n<2*k+1:
        raise ValueError('Require k,h positive and n >= 2*k+1')
    h = min(k,h)
    if k%h:
        raise ValueError('Require h dividing k')
    t = k//h
    f = n-2*k-1
    target = t*(2*k+1)
    p = -(-target//(k+f))
    if p*(k+f)==target and (p*(k-1)-t+1)%2:
        p += 1
    eta = (p*(k-1)-t+1)%2
    return t,h,f,p,eta


def voters(k,h,n):
    t,_,_,p,_ = divisible_parameters(k,h,n)
    return 2*t+p


def level_cols(t,h,d):
    """Return columns with t equal-sized levels and a single hole if required."""
    k = t*h
    if d%2:
        tri = list(zip(*three_columns(t,h)))
        return [tri[2],tri[0],tri[1]]+paired(k,d-3)
    if t%2:
        # Two columns. i + (i+floor(t/2) mod t) occupies t consecutive levels.
        first = list(range(k))
        second = [t*(h-1-i)+(j+t//2)%t for i in range(h) for j in range(t)]
        return [first,second]+paired(k,d-2)
    q = t//2
    # Two columns have deviations 2j-q+1. A second pair contributes +/-1/2.
    first = list(range(k))
    hole = [x+int(x>=k//2) for x in first]
    second = [q*(2*h-1-i)+j for i in range(2*h) for j in range(q)]
    return [hole,first[::-1],first,second]+paired(k,d-4)


def construct_fixed(k,h,n,*,use_p=None):
    t,h,f,p,eta = divisible_parameters(k,h,n)
    if use_p is not None:
        assert f and p<=use_p<=2*t
        p = use_p
        eta = (p*(k-1)-t+1)%2
    if not f:
        return variable_blocks(k,t)
    d = 2*t+p
    H = t*(2*k+1)-p*k
    assert 1<=p<=2*t and H>=eta and p*f-H>=eta
    A,B = [[g+str(i) for i in range(k)] for g in 'AB']
    F = ['F'+str(i) for i in range(f)]
    cols = level_cols(t,h,d)
    def order(names,hole_ballot):
        vs = [at_offsets(names,col) for col in cols[1:]]
        extra = ['gap'] if eta else []
        middle = at_offsets(names+extra,list(cols[0])+([k//2] if eta else []))
        vs.insert(hole_ballot,middle)
        return vs
    b_hole,a_hole = 2*t,2*t+int(p>=2)
    av = order(A,a_hole)
    bv = order(B,b_hole)
    rows = []
    for j in range(2*t):
        rows.append(av[j]+['D']+bv[j]+(F[::-1] if j<p else F))
    left = H-eta
    for j in range(2*t,d):
        a,b = av[j],bv[j]
        lo = int(eta and j==a_hole)
        hi = int(eta and j==b_hole)
        count = min(left,f-hi-lo)
        assert count>=0
        left -= count
        if hi:
            b[k//2] = F[0]
        if lo:
            a[k//2] = F[hi+count]
        rows.append(b+F[hi:hi+count]+a+F[hi+count+lo:]+['D'])
    assert left==0
    return rows


def verify_fixed(limit):
    """Test both sides of every possible change in p, plus small full ranges."""
    if not __debug__:
        raise RuntimeError('Run without -O')
    count = extra = 0
    for k in range(1,limit+1):
        for h in range(1,k+1):
            if k%h:
                continue
            t = k//h
            d0,n0 = minimum(k,h)
            fs = set(range(min(151,n0-2*k+1)))
            for q in range(1,2*t+2):
                u = t*(2*k+1)//q-k
                fs.update(j for j in (u-1,u,u+1,u+2) if j>=0)
            last = None
            for f in sorted(fs):
                n = 2*k+1+f
                rows = construct_fixed(k,h,n)
                d = voters(k,h,n)
                assert check(rows,k,h,voters=d)==n
                assert (d==d0)==(n>=n0)
                assert last is None or last>=d
                last = d
                assert f or d==4*t+1
                raw = 2*t-(-t*(2*k+1)//(k+f))
                assert d in (raw,raw+1)
                count += 1
                extra += d-raw
    print('Divisible fixed-size profiles checked:',count,'parity steps:',extra)


if __name__=='__main__':
    from argparse import ArgumentParser
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--limit',type=int,default=18)
    parser.add_argument('--example',nargs=3,metavar=('K','H','N'),type=int)
    args = parser.parse_args()
    if args.example:
        k,h,n = args.example
        rows = construct_fixed(k,h,n)
        d = voters(k,h,n)
        print('d, n =',(d,n))
        for row in rows:
            print(' '.join(row))
        check(rows,k,h,True,voters=d)
    else:
        verify_fixed(args.limit)
