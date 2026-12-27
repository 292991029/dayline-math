"""Direct score checks for the non-divisible cap. No external packages."""
from collections import Counter
from minimal import three_columns


def at_offsets(names,col):
    n = len(names)
    result = [None]*n
    for name,offset in zip(names,col):
        result[n-1-offset] = name
    assert None not in result
    return result


def paired(n,d):
    lo = list(range(n))
    assert d>=0 and d%2==0
    return [lo,lo[::-1]]*(d//2)


def params(k, h):
    assert 1 < h < k and k % h
    t, r = k // h + 1, k % h
    m, u = t*r, h-r
    w = k-m
    e = (m-t) % 2
    g = (2*t-1)*m + t - 2*w
    p = ((2*t-3)*k-1+e)//2
    return t, r, m, u, w, e, g, p


def universal(k, h):
    t = (k+h-1)//h
    a,b = [[c+str(i) for i in range(k)] for c in 'AB']
    z = k-t
    f = [f'F{i}' for i in range(2*t*k)]
    def spread(names, start):
        row = []
        for i, name in enumerate(names):
            if i and i % h:
                row.append(f[start+i-i//h-1])
            row.append(name)
        return row[::-1]
    rows = [spread(a,0)+['D']+spread(b,z)+f[2*z:], a+['D']+b+f[::-1]]
    for _ in range(t-1):
        rows.extend([a+['D']+b+f, a[::-1]+['D']+b[::-1]+f])
    rows.append(b+f+a+['D'])
    return rows


def core(k, h):
    t,r,m,u,w,e,g,p = params(k,h)
    if w > m+1:
        raise ValueError("outside the sufficient range")
    a,b = [[c+str(i) for i in range(m)] for c in 'AB']
    x,y = [[c+str(i+m) for i in range(w)] for c in 'AB']
    f = [f'F{i}' for i in range(g)]
    hole = ['H'] if e else []
    triples = three_columns(t,r)
    def block(names, j):
        row = sorted(names, key=lambda v: -triples[int(v[1:])][j])
        if e and j==2:
            row.insert(m//2, 'H')
        return row
    rows = []
    for j in range(2*t-2):
        aj,bj = [(0,2),(1,0)][j] if j<2 else (None,None)
        sign = 1 if j%2==0 else -1
        amid = block(a,aj) if j<2 else a[::sign]
        bmid = block(b,bj) if j<2 else b[::sign]
        rows.append(x[::sign]+amid+['D']+bmid+y[::-sign]+
                    (f if j!=1 else f[::-1])+(hole if j else []))
    # In U and L the outer positions are mirrors, interchanging X and Y.
    # The third column of X is realized at the bottom of L.
    delta = (w-t+1)%2
    special = three_columns(t-1,u)
    def sub(names, j):
        return [names[i] for i in sorted(range(w), key=lambda i:-special[i][j])]
    pool = f+hole
    top = sub(y,0)[::-1]
    last = sub(x,2)
    if delta:
        last.insert(w//2,pool[p])
    tail = top+pool[:p]+last
    rest = pool[p+delta:]
    swap = dict(zip(x+y,y+x))
    rows += [[swap.get(v,v) for v in tail[::-1]]+a+['D']+b+rest,
             rest[::-1]+a[::-1]+['D']+b[::-1]+tail,
             block(b,1)+sub(y,1)[::-1]+f+sub(x,1)+block(a,2)+['D']]
    return rows


def second(k,h):
    t,r,m,u,w,e,g,p = params(k,h)
    lam, rem = divmod(w,m)
    loss, rem2 = divmod((2*t+1)*(w-m-1), 2*(1+3*lam))
    if w<=m+1 or rem or rem2 or e or (w-t+1)%2 or t<3:
        raise ValueError("outside the second family")
    f = g+2*lam*loss
    assert f>=0
    a = [f'A{i}' for i in range(m)]
    x = [f'A{i+m}' for i in range(w)]
    z = [f'F{i}' for i in range(f)]
    swaps, b = divmod(loss,m)
    assert swaps<=2*t-4
    def mirror(names):
        return ['B'+v[1:] for v in reversed(names)]
    def col(names, matrix, j):
        return [names[i] for i in sorted(range(len(names)),key=lambda i:-matrix[i][j])]
    ac,xc = three_columns(t,r),three_columns(t-1,u)
    regular = []
    # The order inside each small block is reversed to make its offset i mod m.
    special = [v for i,v in enumerate(x) if i%m<b]
    rest = [v for i,v in enumerate(x) if i%m>=b]
    first = rest+special
    regular += [rest+a+special,first[::-1]+a[::-1]]
    for j in range(2*t-4):
        rotated = sorted(x,key=lambda v: -((int(v[1:])-m)//m*m+(int(v[1:])-b)%m))
        xx = rotated if j==0 else x[::(1 if j%2 else -1)]
        aa = a[::(1 if j%2 else -1)]
        regular.append(aa+xx if j<swaps else xx+aa)
    votes = [v+['D']+mirror(v)+(z[::-1] if i==1 else z) for i,v in enumerate(regular)]
    au = col(x,xc,0)+col(a,ac,0)
    al,xl = col(a,ac,1),col(x,xc,1)
    ae = col(x,xc,2)+col(a,ac,2)
    votes += [mirror(xl)+z+au+['D']+mirror(al),
              al+['D']+mirror(au)+z[::-1]+xl,
              mirror(ae)+z+ae+['D']]
    return votes


def six():
    a,b = ['A0','A1'],['B0','B1']
    def mirror(v):
        return ['B'+z[1:] if z.startswith('A') else z for z in v[::-1]]
    x = ['A'+str(i+2) for i in range(4)]
    f = ['F0','F1']
    # X2 loses two points in row 1 and gets one back on U from X3.
    row = [x[0],x[1],x[3]]+a+[x[2]]
    row2 = [x[2],x[3],x[1],x[0]]+a[::-1]
    au = [x[2],x[3],x[1],x[0]]+a
    xl = f[:1]+[x[1],x[0],x[3],x[2]]+f[1:]
    al = a[::-1]
    ae = [x[2],x[0],x[3],x[1]]+a
    return [row+['D']+mirror(row)+f, row2+['D']+mirror(row2)+f[::-1],
            mirror(xl)+au+['D']+mirror(al),al+['D']+mirror(au)+xl,
            mirror(ae)+f+ae+['D']]


def seven():
    a,b = ['A0','A1'],['B0','B1']
    def mirror(v):
        return ['B'+z[1:] if z.startswith('A') else z for z in v[::-1]]
    x = ['A'+str(i+2) for i in range(5)]
    f = ['F0','F1']
    # Indices 1,3 lose two in the first normal ballot.
    row = [x[0],x[2],x[4]]+a+[x[1],x[3]]
    row2 = [x[3],x[1],x[4],x[2],x[0]]+a[::-1]
    # U column shifted up by one for 1 and 3, down by one for 2 and 4.
    au = [x[1],x[2],x[0],x[3],x[4]]+a
    xl = x[:0:-1]+f[:1]+x[:1]+f[1:]
    al = a[::-1]
    ae = [x[i] for i in [0,3,1,4,2]]+a
    return [row+['D']+mirror(row)+f, row2+['D']+mirror(row2)+f[::-1],
            mirror(xl)+au+['D']+mirror(al),al+['D']+mirror(au)+xl,
            mirror(ae)+f+ae+['D']]


def bounds(k,h):
    t,r,m,u,w,e,g,p = params(k,h)
    n0 = (2*t+1)*m+t+1+e
    a = (2*t-1)*k*k+t*k-4*k*w-w
    n1 = 2*k+1+max(0,-(-a//(k+2*w)))
    f = max(n0,n1)-2*k-1
    R = f*(k+2*w)-a
    rho = ((k*(t-1)-w)//2 - (2*t+1)*k*(k-1)//2 + (f+1)*w)%k
    assert (R-2*rho)%k==0
    if R<2*k+f and R<2*rho:
        f+=1
    return 2*k+1+f, (2*t+2)*k+1


def check(rows,k,h,verbose=False,*,voters=None):
    t = (k+h-1)//h
    n = len(rows[0])
    assert len(rows)==(2*t+1 if voters is None else voters)
    names = set(rows[0])
    assert n>=2*k+1 and 'D' in names
    committees = [{i for i in names if i.startswith(prefix)} for prefix in 'AB']
    assert all(len(group)==k for group in committees)
    for row in rows:
        assert len(row)==len(names)==n and set(row)==names
    for post, group in enumerate(committees):
        scores = Counter()
        for row in rows:
            ballot = [v for v in row if not post or v!='D']
            scores.update({v:i for i,v in enumerate(reversed(ballot))})
        if verbose:
            print(scores)
        assert sum(scores.values()) == len(rows)*(n-post)*(n-post-1)//2
        assert max(Counter(scores.values()).values())<=h, (k,h,'cap',post)
        order = sorted(scores, key=scores.get, reverse=True)
        assert scores[order[k-1]]>scores[order[k]], (k,h,'cutoff',post)
        assert set(order[:k])==group, (k,h,'winner',post)
    return n


def coefficient(n,k,h):
    """Reference evaluation of Section 7 on tiny inputs only.

    The names are fixed in the order D, A, B, F. Grouping column states by
    their used positions and occupied score slots evaluates the product.
    """
    from itertools import product
    t = (k+h-1)//h
    d = 2*t+1
    f = n-2*k-1
    assert f>=0
    answer = 0
    columns = [(v, sum(v), tuple(1<<i for i in v)) for v in product(range(n),repeat=d)]
    for threshold in range(d*(n-1)-2*t+2):
        for pos, sd, masks in columns:
            if sd>=threshold+t:
                continue
            allowed = {z:[] for z in 'ABF'}
            for v, s, bits in columns:
                if any(a==b for a,b in zip(v,pos)):
                    continue
                sp = s-sum(a>b for a,b in zip(v,pos))
                c = threshold
                if c+t<=s<c+2*t and c-t-1<=sp<c-1:
                    allowed['A'].append((s,sp,bits))
                if c<=s<c+t and c-1<=sp<c+t-1:
                    allowed['B'].append((s,sp,bits))
                if s<c+t and sp<c-1:
                    allowed['F'].append((s,sp,bits))
            states = {(masks,(sd,),()):1}
            for group in 'A'*k+'B'*k+'F'*f:
                updates = Counter()
                for (used,old,new),ways in states.items():
                    for s,sp,bits in allowed[group]:
                        if any(i & j for i,j in zip(used,bits)):
                            continue
                        if old.count(s)>=h or new.count(sp)>=h:
                            continue
                        state = (tuple(i|j for i,j in zip(used,bits)),
                                 tuple(sorted(old+(s,))), tuple(sorted(new+(sp,))))
                        updates[state]+=ways
                states = updates
                if not states:
                    break
            answer += sum(states.values())
    return answer


if __name__=='__main__':
    from argparse import ArgumentParser
    parser = ArgumentParser()
    parser.add_argument('--limit',type=int,default=50)
    opt = parser.parse_args()
    if not __debug__:
        raise RuntimeError("Run without -O")
    counts = Counter()
    for k in range(3,opt.limit+1):
        for h in range(2,k):
            if not k%h:
                continue
            lo,hi = bounds(k,h)
            assert check(universal(k,h),k,h)==hi and lo<=hi
            counts['universal']+=1
            for make in [core,second]:
                try:
                    votes = make(k,h)
                except ValueError:
                    continue
                assert check(votes,k,h)==lo
                counts[make.__name__]+=1
    print('Grid',opt.limit,dict(counts))
    for r in range(1,22,2):
        assert check(second(9*r,4*r),9*r,4*r)==27*r+2
    for k,h in [(45,21),(175,42),(567,93)]:
        assert check(second(k,h),k,h)==bounds(k,h)[0]
    print('Second family verified on 11 odd r and 3 more parameter pairs')
    # With fixed D, A, B and two free filler names: 30*5!/(5*4*3)=60.
    for n,h,target in [(4,1,0),(5,1,36),(5,2,60)]:
        actual = coefficient(n,1,h)
        assert actual==target,(n,h,target,actual)
        print('Coefficient',n,1,h,actual)
    assert check(six(),6,5)==bounds(6,5)[0]==15
    assert check(seven(),7,6)==bounds(7,6)[0]==17
    print('Parity obstruction witness verified')
    for k,h in [(3,2),(4,3),(5,4),(9,4),(6,5),(7,6)]:
        lo,hi = bounds(k,h)
        print((k,h),'lower',lo,'general upper',hi)
