"""The smallest possible field, n=2k+1. See TIGHT.md. Python 3.10+."""
from verify import check, three_columns, at_offsets, paired


def cutoff(k,h):
    t = (k+h-1)//h
    m = t*(k-(t-1)*h)
    return 4*t-(3 if k>=4*m+t else 1 if 3*k>=4*m+t else -1)


def variable_blocks(k,t):
    """4t+1 votes. Each block has length t, except possibly the last."""
    A,B = [[g+str(i) for i in range(k)] for g in 'AB']
    last,x = [],[]
    for b in range(0,k,t):
        length = min(t,k-b)
        last.extend(A[b:b+length]+B[b:b+length])
        x.extend(range(k-b-length,k-b))
    order = [x,list(reversed(range(k)))]+paired(k,4*t-2)
    rows = []
    for v,col in enumerate(order):
        a,b = at_offsets(A,col),at_offsets(B,col)
        rows.append(a+['D']+b if v<2*t else b+a+['D'])
    return rows+[last[::-1]+['D']]


def transfer_pair(k,T,top=(),pivot=None):
    """x+y-(k-1) = k*1_T-|T| + 1_top-|top|*1_pivot."""
    high = set(T)
    low = set(range(k))-high
    up = set(top)-{pivot}
    n = len(high)
    if pivot is None:
        assert not up
        order = sorted(low)+sorted(high)
    elif pivot in high:
        order = (sorted(low-up)+sorted(low&up)+sorted(high&up)+
                 [pivot]+sorted(high-up-{pivot}))
    else:
        assert not (high&up)
        order = sorted(low-up-{pivot})+sorted(up)+[pivot]+sorted(high)
    x,y = [None]*k,[None]*k
    for j,i in enumerate(order):
        y[i] = k-1-((j+n)%k)
        x[i] = j+int(i in up)-len(up)*int(i==pivot)
        assert x[i]+y[i]==k-1+k*int(i in high)-n+int(i in up)-len(up)*int(i==pivot)
    assert sorted(x)==sorted(y)==list(range(k))
    return x,y


def uniform_with_step(k,b):
    """x+y+i+1_{i>=k-b} has just two values (or one at an endpoint)."""
    tri = sorted(three_columns(1,k),key=lambda row:row[2])
    x,y = [list(col) for col in list(zip(*tri))[:2]]
    z = [x[i]+y[i]+i+int(i>=k-b) for i in range(k)]
    bottom = min(z)
    assert max(z)<=bottom+1
    return [x,y],{i for i,a in enumerate(z) if a>bottom}


def two_levels(k,t,I,flags):
    """Return L (I at the bottom) and a second whole-group column."""
    w = len(I)
    x,y = [None]*k,[None]*k
    for group,q,base,alt in [(I,t-1,0,k-w),(set(range(k))-I,t,w,0)]:
        size = len(group)
        if q%2:
            assert not (flags&group) or flags>=group
            order = sorted(group)
        else:
            assert len(flags&group)*2==size
            order = sorted(group-flags)+sorted(group&flags)
        for a,i in enumerate(order):
            x[i] = base+a
            if q%2:
                b,j = divmod(a,q)
                y[i] = alt+size-q*(b+1)+(j+q//2)%q
            else:
                b,j = divmod(a,q//2)
                y[i] = alt+size-(q//2)*(b+1)+j
    return x,y


def five_side(k,w,shift,b,new):
    """Two shift columns + a triangular array whose column x is the L order."""
    q = k//2
    x,y = [],[]
    for i in range(k):
        if k%2:
            j = (i+q)%k
            x.append(3*q-i-j)
            y.append(j)
        else:
            a = i+int(i>=q)
            j = (a+q+1)%(k+1)
            x.append(3*q-a-j)
            y.append(j-1)
    top = set(range(k-b,k))
    V = set(range(k-shift,k))
    pivot = k-1-shift
    I = {i for i in range(k) if x[i]<w}
    assert V|{pivot}<=I and len(I)==w
    if new:
        signed = [i+k*int(i in V)+b*int(i==pivot) for i in range(k)]
        pair = list(transfer_pair(k,I-V,top,pivot))
    else:
        signed = [i+shift+int(i in top) for i in range(k)]
        pair = list(transfer_pair(k,I))
    order = sorted(set(range(k))-I)+sorted(I)
    return [[col[i] for i in order] for col in pair+[y,x,signed]]


def tight_side(k,t,w,d,shift,b,new,extra=0):
    if d==5:
        return five_side(k,w,shift,b,new)
    if d%2:
        tri,flags = uniform_with_step(k,b)
    else:
        tri,flags = [list(reversed(range(k)))],set(range(k-b,k))
    assert len(flags)==(w+(1-t%2)*k)//2
    top = set(range(k-b,k))
    V = set(range(k-shift,k))
    pivot = k-1-shift
    signed = [i+shift+int(i in top) for i in range(k)]
    if new:
        signed = [i+k*int(i in V)+b*int(i==pivot) for i in range(k)]
    if t%2:
        I = flags|set(sorted(set(range(k))-flags)[:w//2])
    else:
        I = set(sorted(flags)[:w])
    if new and d in (6,7):
        if k==8 and d==7:
            assert (w,shift,b)==(4,3,2)
            I = {0,3,6,7}
            signed[3],signed[5] = signed[5],signed[3]
            transfers = [(7,0,1,2,4,5,3,6),(7,6,5,2,0,3,4,1)]
        else:
            I = V|({pivot} if b>shift else set())
            assert I<=flags and len(I)<=w
            I.update(sorted(flags-I)[:w-len(I)])
            transfers = list(transfer_pair(k,I-V,top,pivot))
    else:
        transfers = list(transfer_pair(k,I))
        if new:
            transfers += list(transfer_pair(k,set(range(k))-V,top,pivot))
    assert len(I)==w
    L,other = two_levels(k,t,I,flags)
    cols = [other]+tri+transfers
    cols += paired(k,d-2-len(cols))
    cols.insert(2*t-1+extra,L)
    # Rename so A0 or B0 comes first and peripheral candidates come last.
    order = sorted(set(range(k))-I)+sorted(I)
    return [[col[i] for i in order] for col in cols+[signed]]


def tight_assemble(k,t,w,d,old,new,extra=0):
    A,B = [[g+str(i) for i in range(k)] for g in 'AB']
    av = [at_offsets(A,col) for col in old[:-1]]
    bv = [at_offsets(B,col)[::-1] for col in new[:-1]]
    v = 2*t-2+extra
    rows = [av[i]+['D']+bv[i] for i in range(v)]
    rows += [bv[v+1][:w]+av[v]+['D']+bv[v+1][w:],
             av[v+1][:k-w]+['D']+bv[v]+av[v+1][k-w:]]
    for i in range(v+2,d-1):
        rows.append(bv[i]+av[i]+['D'])
    rows.append(at_offsets(A+B,old[-1]+[2*k-1-x for x in new[-1]])+['D'])
    return rows


def tight(k,h):
    if k<1 or h<1:
        raise ValueError("k,h must be positive")
    t = (k+h-1)//h
    d = cutoff(k,h)
    j = 4*t-d
    if j<0:
        return variable_blocks(k,t)
    if d==7:
        h = k-(3*k-2)//8
    w = k-t*(k-(t-1)*h)
    s = ((4*w-j*k-t)*k+w)//2
    assert 0<s<k*k and k>w
    shift,b = divmod(s,k)
    old,new = [tight_side(k,t,w,d,shift,b,side) for side in (False,True)]
    return tight_assemble(k,t,w,d,old,new)


def even_cutoff(k,h):
    t = (k+h-1)//h
    m = t*(k-(t-1)*h)
    if m==k:
        return 4*t+4
    return 4*t+int(2*k<4*m+t+1)*2


def even_tight(k,h):
    """At the minimal even voter count the post-deletion cutoff gap is 2."""
    t = (k+h-1)//h
    w = k-t*(k-(t-1)*h)
    d = even_cutoff(k,h)
    a = (4*w-(4*t+2-d)*k-t-1)*k+w
    assert a%2==0 and 0<=a<2*k*k
    shift,b = divmod(a//2,k)
    old,new = [tight_side(k,t,w,d,shift,b,side,extra=1) for side in (False,True)]
    return tight_assemble(k,t,w,d,old,new,extra=1)


def verify_tight(limit):
    from collections import Counter
    if not __debug__:
        raise RuntimeError('Run without -O')
    counts = Counter()
    for k in range(1,limit+1):
        for h in range(1,k+1):
            d = cutoff(k,h)
            t = (k+h-1)//h
            w = k-t*(k-(t-1)*h)
            rhs = (4*k+1)*(t*k-w)
            assert (d-2)*k*k<rhs<=d*k*k
            rows = tight(k,h)
            assert check(rows,k,h,voters=d)==2*k+1
            counts[4*t-d] += 1
    print('Smallest candidate pool, checked:',sum(counts.values()),'by 4t-d:',dict(counts))


if __name__=='__main__':
    from argparse import ArgumentParser
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--limit',type=int,default=60)
    parser.add_argument('--example',nargs=2,metavar=('K','H'),type=int)
    args = parser.parse_args()
    if args.example:
        k,h = args.example
        rows = tight(k,h)
        d = cutoff(k,h)
        print('d, n =',(d,2*k+1))
        for row in rows:
            print(' '.join(row))
        check(rows,k,h,True,voters=d)
    else:
        verify_tight(args.limit)
