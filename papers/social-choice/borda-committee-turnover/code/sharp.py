"""Constructive checks of candidate minima. Run with Python 3.10+, without -O."""
from collections import Counter
from dataclasses import dataclass
from itertools import accumulate
from math import gcd
from verify import params, bounds, check, core, three_columns, at_offsets, paired
from tight import tight
from minimal import balanced
from transfers import corrections, ring_rows


@dataclass
class Case:
    k: int
    h: int

    def __post_init__(self):
        k,h = self.k,self.h
        t,r,m,u,w,e,g,_ = params(k,h)
        d = 2*t+1
        self.t,self.r,self.m,self.u,self.w,self.e,self.g = t,r,m,u,w,e,g
        self.delta = (w-t+1)%2
        self.d = d
        self.n = bounds(k,h)[0]
        f = self.f = self.n-2*k-1
        R = f*(k+2*w)-((2*t-1)*k*k+t*k-4*k*w-w)
        rho = ((k*(t-1)-w)//2 - d*k*(k-1)//2 + (f+1)*w)%k
        assert R>=2*rho and (R-2*rho)%k==0
        self.skew = sig = ((R-2*rho)//k)%2
        self.s = (R-k*sig)//2
        self.a2 = f-g-sig
        self.b2 = (2*t-3)*k-1-2*f-self.a2
        assert self.a2%2==e and self.b2%2==self.delta
        assert self.a2*m-self.b2*w==2*self.s


def ordinary(s,l):
    """Three columns, compressing any central hole."""
    n = s*l
    col = list(map(list,zip(*three_columns(s,l))))
    if (n-s)%2:
        col[2] = [i-(i>n//2) for i in col[2]]
    return col


def assign_pairs(entries,A2):
    """Place a minority of marks in distinct pairs, retaining the crossing prefix."""
    n = len(entries)
    q = n//2
    a,half = divmod(A2,2)
    high = sum(h for t,h,row in entries)
    minority = int(high<=q)
    labels = [i for i,(tag,h,row) in enumerate(entries) if h==minority]
    pos = [None]*n
    left = [i for i in labels if entries[i][0]==2]
    mid = [i for i in labels if entries[i][0]==1]
    right = [i for i in labels if entries[i][0]==0]
    if mid:
        pos[a]=mid[0]
    if not mid or a<q:
        pos[:len(left)]=left
    if not mid or a>=q:
        pos[n-len(right):]=right
    for i in labels:
        if i in pos:
            continue
        choices = range(q) if entries[i][0]==2 else range(q,n)
        p = next(j for j in choices if pos[j] is None and pos[(j+q)%n] is None)
        pos[p]=i
    remaining = set(range(n))-set(pos)
    for tag,idx in [(2,range(a)),(1,range(a,a+half)),(0,range(a+half,n))]:
        names = iter(sorted(j for j in remaining if entries[j][0]==tag))
        for i in idx:
            if pos[i] is None:
                pos[i] = next(names)
    assert sorted(pos)==list(range(n))
    return pos


def binary_cols(c,A2):
    """For t=3 the three spare columns create two levels and control the marks."""
    n,m = c.w,c.m
    q = n//2
    entries = corrections(n,m,A2)
    ids = assign_pairs(entries,A2)
    first = list(range(n))
    last = [(i+q)%n for i in first]
    third = [None]*n
    for i in range(q):
        for bit in (0,1):
            if all(0<=v+int(last[j]>=n-c.s%n)-entries[ids[j]][1]<=1
                   for j,v in [(i,bit),(i+q,1-bit)]):
                third[i]=2*(q-1-i)+bit
                third[i+q]=2*(q-1-i)+1-bit
                break
        else:
            raise AssertionError('binary pair')
    return [first]+list(zip(*(entries[j][2] for j in ids)))+[third,last]


def binary_gain_pair(m,w):
    """Half the core gains one point. Cycle the high rows in batches of w."""
    assert m%2==0
    high = m//2
    rows = []
    for i in range(m):
        if i<high:
            start = i-i%w
            end = min(start+w,high)
            j = i+1 if i+1<end else start
        else:
            j = i
        rows.append((int(i<high),int(i<high)+i-j,[j,m-1-i]))
    return rows


def levels(q,count,d):
    """First column controls the possible half-step. All positions are compressed."""
    n = q*count
    if d%2:
        tri = ordinary(q,count)
        return [tri[2],tri[0],tri[1]]
    x = list(range(n))
    y = []
    for i in x:
        if q%2:
            block,j = divmod(i,q)
            y.append(n-(block+1)*q+(j+q//2)%q)
        else:
            block,j = divmod(i,q//2)
            y.append(n-(block+1)*(q//2)+j)
    return [x,y]


def column_order(priority):
    """Rank by nondecreasing priority, breaking ties by input index."""
    names = sorted(range(len(priority)),key=priority.__getitem__)
    col = [0]*len(names)
    for i,j in enumerate(names):
        col[j] = i
    return col


def matching_rows(lev,entries):
    ids = sorted(range(len(lev)),key=lev.__getitem__)
    ordered = [None]*len(lev)
    for i,entry in zip(ids,sorted(entries,key=lambda r:r[0])):
        assert lev[i]==entry[0]
        ordered[i] = entry
    return ordered


def block_columns(c):
    """Return the two offset tables, indexed by ordinary votes, U, E's, L."""
    d,t,w,m = c.d,c.t,c.w,c.m
    z,A2 = divmod(c.a2,2*w)
    ac = levels(t,c.r,d)
    xc = levels(t-1,c.u,d)
    v,l = divmod(c.s,w)
    costs = [(c.b2+c.delta)//2+v+int(x>=w-l)-c.delta*int(x>=w//2)-z*m
             for x in xc[0]]
    gains = [A2//2+c.e*int(x>=m//2) for x in ac[0]]
    assert sum(costs)==sum(gains)==m*A2//2
    if A2==0:
        # Whole crossings alone suffice, including the five-vote tight core.
        assert not any(gains) and not any(costs)
        ac += paired(m,d-len(ac))
        xc = paired(w,d-len(xc))+xc[1:]+xc[:1]
        return ac,xc,z,[0]*m
    if m>=w:
        # Gain vector on the larger group. Achieve all crossings on vote 0,
        # producing only two adjacent costs on the smaller group.
        if d==7 and c.e:
            assert c.a2==1 and t==3
            entries = binary_gain_pair(m,w)
        else:
            entries = ring_rows(m,w,sum(gains))
        if not c.e:
            marks = [e[1] for e in entries]
            order = column_order(marks)
            by_rank = sorted(range(m),key=ac[0].__getitem__)
            ac = [[col[by_rank[i]] for i in order] for col in ac]
        elif d==6:
            assert t==2
            # Each binary level follows the gain itself. No dedicated pair needed.
            marks = [e[1] for e in entries]
            x = column_order(marks)
            ac = [x,[m-1-i for i in x]]
        else:
            entries = matching_rows(gains,entries)
            marks = [e[1] for e in entries]
            x = column_order(marks)
            ac = [x,[m-1-i for i in x]]+ac
        ac += list(zip(*(e[2] for e in entries)))
        ac += paired(m,d-len(ac))
        x = column_order([-b for b in costs])
        xc = [x,[w-1-i for i in x]]+paired(w,d-2-len(xc))+xc[1:]+xc[:1]
        steps = sorted(marks)
    else:
        # Mark low offsets of the peripheral group. Match by cost.
        steps = [A2//2+c.e*int(i>=m//2) for i in range(m)]
        ac += paired(m,d-len(ac))
        if d==7:
            assert t==3
            xc = binary_cols(c,A2)
        else:
            entries = corrections(w,m,A2)
            b = min(costs)
            real = [(b+hi,m*tg//2,row) for tg,hi,row in entries]
            entries = matching_rows(costs,real)
            x = column_order([-e[1] for e in entries])
            pad = d-6-len(xc)
            xc = ([x,[w-1-i for i in x]]+list(zip(*(e[2] for e in entries)))+
                  paired(w,pad)+xc[1:]+xc[:1])
    assert len(ac)==len(xc)==d
    return ac,xc,z,steps


def block_orders(c):
    ac,xc,z,steps = block_columns(c)
    a = ['A'+str(i) for i in range(c.m)]
    x = ['A'+str(i+c.m) for i in range(c.w)]
    orders = []
    for j in range(c.d):
        core = at_offsets(a,ac[j])
        outer = at_offsets(x,xc[j])
        if j==0:
            combined = []
            last = 0
            bottom = outer[::-1]
            for name,b in zip(core[::-1],steps):
                combined.extend(bottom[last:b])
                combined.append(name)
                last = b
            orders.append(outer[:c.w-last]+combined[::-1])
        elif j<=z or j==c.d-1:
            orders.append(core+outer)
        else:
            orders.append(outer+core)
    orders.insert(2*c.t-1,orders.pop())
    return orders


def dual(v):
    return ['B'+x[1:] if x.startswith('A') else x for x in reversed(v)]


def join(c,aw,core_l,tail):
    """Regular, U, L, E. aw has d-1 whole A orders."""
    f = ['F'+str(i) for i in range(c.f)]
    regular = [v+['D']+dual(v)+(f[::-1] if i==1 else f) for i,v in enumerate(aw[:-2])]
    U = dual(tail)+aw[-2]+['D']+dual(core_l)
    L = core_l+['D']+dual(aw[-2])+tail
    E = dual(aw[-1])+f[:c.f-c.skew]+aw[-1]+f[c.f-c.skew:]+['D']
    return regular+[U,L,E]


def general(c):
    """Interleaving at one regular ballot. Used for both core and mean bounds."""
    assert c.w<=c.m+1 or c.t>=3
    w = c.w
    arr = block_orders(c)
    lrow = arr.pop(2*c.t-1)
    core_order,outer = lrow[:c.m],lrow[c.m:]
    v,l = divmod(c.s,w)
    f = ['F'+str(i) for i in range(c.f)]
    assert c.s<=w*len(f)
    p = len(f)-v-int(l>0)
    tail = f[:p]+outer[:l]+f[p:p+int(l>0)]+outer[l:]+f[len(f)-v:]
    return join(c,arr,core_order,tail)


def paired_jumps(w,m,B,l):
    """Match start set X to end set Y so jump lengths pair to m (or are 0).
    X is [0,w) for odd w. For even w, X=[0,w] less its midpoint.
    Y consists of [B,B+w] with B+w-l deleted.
    """
    even = int(w%2==0)
    W = w+even
    H = w+B-l
    C = w//2 if even else w+B
    assert (B*W+C-H)%m==0 and 0<=B<m and W-B>=m and C>=B
    X = sorted(set(range(W)) - ({C} if even else set()))
    Y = sorted(set(range(B,B+w+1)) - {H})
    p = m//gcd(m,W)
    cnt = B%p
    # Directed arcs q->q+W, plus the arc H->C. A backward jump by
    # whole multiples of m is realized by cutting a chain instead.
    starts,ends = {},{}
    plain = []
    cut = H>C and not cnt
    if cnt:
        q = C%m
        for _ in range(cnt):
            plain.append(q)
            q = (q+W)%m
        assert q==H%m
        starts[H%m],ends[C%m] = H,C
    elif not cut and H!=C:
        starts[H%m],ends[C%m] = H,C
    seen = set(plain)|set(starts)
    if H==C and even:
        seen.add(C%m)
    for seed in [C%gcd(m,W)]+list(range(gcd(m,W))):
        if len(plain)==B:
            break
        if seed in seen:
            continue
        chain1 = [(seed+i*W)%m for i in range(p)]
        if seen.isdisjoint(chain1):
            plain.extend(chain1)
            seen.update(chain1)
    assert len(plain)==B and (not cut or C%m in seen)
    # Any low ordinary label which is itself a source residue is used there.
    free = iter(sorted(set(range(B))-set(plain)))
    for q in plain:
        j = q if q<B else next(free)
        starts[q] = j
        ends[(q+W)%m] = W+j
    pairs = {}
    for q,x in starts.items():
        y = ends[q]
        assert x<=y,(q,x,y)
        middle = list(range(x+1+(q-x-1)%m,y,m))
        path = [x]+middle+[y]
        for i,j in zip(path,path[1:]):
            if i==j or (cut and q==C%m and C<=i<H):
                continue
            assert i not in pairs and 0<j-i<=m,(q,x,y,i,j)
            pairs[i]=j
    result = {x:pairs.get(x,x) for x in X}
    assert sorted(result.values())==Y and set(pairs)<=set(X)
    return result


def ordinary_five(c,costs):
    """Make the two regular A blocks with constant core gains and given costs."""
    w,m,a = c.w,c.m,c.a2//2
    assert c.t==2 and 0<=a<=w and c.a2==2*a and len(costs)==w
    z = min(a,w-a)
    deficits = 2*a>w
    want = [m-v if deficits else v for v in costs]
    ids = [[] for _ in range(m+1)]
    for i,x in enumerate(want):
        assert 0<=x<=m
        ids[x].append(i)
    lengths = []
    for i in range(1,m//2):
        assert len(ids[i])==len(ids[m-i])
        lengths.extend([i]*len(ids[i]))
    assert len(ids[m//2])%2==0
    lengths += [m//2]*(len(ids[m//2])//2)+[m]*len(ids[m])
    assert len(lengths)==z and len(ids[0])>=len(ids[m])
    lengths.reverse()
    # P[j] is the number of I names below core offset j on ballot 1.
    hist = Counter(lengths)
    P = list(accumulate(hist[x] for x in range(m,0,-1)))
    P2 = [a-x for x in P[::-1]]
    A = [f'A{i}' for i in range(m)]
    I = [f'A{m+i}' for i in range(w)]
    second = [m-x for x in lengths]
    if deficits:
        ci = lengths+second+[m]*(w-2*z)
    else:
        ci = lengths+[0]*(w-2*z)+second
    labels = [I[ids[m-i if deficits else i].pop()] for i in ci]

    def interleave(old,ext,steps):
        v = []
        low = 0
        for name,x in zip(old,steps):
            v.extend(ext[low:x])
            v.append(name)
            low = x
        return (v+ext[low:])[::-1]

    v1 = interleave(A,labels,P)
    v2 = interleave(A[::-1],labels[::-1],P2)
    old = [at_offsets(A,col) for col in ordinary(2,m//2)]
    return [v1,v2],old,I


def five_fill(c):
    """Five voters, w>m+1 and at least one extra candidate."""
    w,m = c.w,c.m
    v,l = divmod(c.s,w)
    B = (c.b2+c.delta)//2+v
    assert c.t==2 and c.a2<=w and 0<c.f and c.s<=c.f*w
    match = paired_jumps(w,m,B,l)
    target = sorted(match.values())
    idx = {x:i for i,x in enumerate(target)}
    ords,costs = [],[]
    for a,b,x in three_columns(1,w):
        ords.append((a,b,idx[match[x]]))
        costs.append(match[x]-x)
    full,old,I = ordinary_five(c,costs)
    for j,col in enumerate(zip(*ords)):
        ext = at_offsets(I,col)
        if j<2:
            full.append(ext+old[j])
    F = [f'F{i}' for i in range(c.f)]
    b = c.f-v-int(l>0)
    tail = F[:b]+ext[:l]+F[b:b+int(l>0)]+ext[l:]+F[c.f-v:]
    return join(c,full,old[2],tail)


def minimum(k,h):
    """Return (fewest voters, fewest candidates at that voter count)."""
    if not (isinstance(k,int) and isinstance(h,int) and k>0 and h>0):
        raise ValueError("k and h must be positive integers")
    h = min(k,h)
    t = (k+h-1)//h
    m = t*(k-(t-1)*h)
    w = k-m
    g = (2*t-1)*m+t-2*w
    N = (2*t-1)*k*k+t*k-4*k*w-w
    f = max(0,g+(m-t)%2,-(-N//(k+2*w)))
    if f%2 and f*(k+2*w)-N<k:
        f += 1
    return 2*t+1,2*k+1+f


def construct(k,h):
    """Attain the lexicographic minimum for every positive pair (k,h)."""
    minimum(k,h)
    h = min(k,h)
    if k%h==0:
        return balanced(k//h,h)
    c = Case(k,h)
    if c.w<=c.m+1 or c.t>=3:
        return general(c)
    if c.f:
        return five_fill(c)
    return tight(k,h)


def check_jump(m,w,B,l):
    even=w%2==0
    W=w+even
    C=w//2 if even else w+B
    H=w+B-l
    a,r=divmod(B*W+C-H,m)
    if r or a<0 or 2*a>w:return None
    table=paired_jumps(w,m,B,l)
    assert set(table)==set(range(W))-{C}
    assert set(table.values())==set(range(B,B+w+1))-{H}
    hist=Counter(y-x for x,y in table.items())
    assert all(0<=x<=m for x in hist)
    assert all(hist[x]==hist[m-x] for x in range(1,m))
    assert hist[m//2]%2==0 and hist[0]-hist[m]==w-2*a
    return 1 if B%(m//gcd(m,W)) else (2 if H<C else 3 if H==C else 4)


def check_intervals(limit):
    """All admissible pairs of intervals in the five-vote range, in four classes."""
    counts,real=Counter(),Counter()
    for m in range(2,limit+1,2):
        for w in range(m+2,3*m+2):
            W=w+(w%2==0)
            for B in range(min(m//2,W-m)+1):
                C=w//2 if w%2==0 else w+B
                for l in range((w+B-C-B*W)%m,w,m):
                    j=check_jump(m,w,B,l)
                    if j:counts[j]+=1
            c=Case(w+m,w+m-m//2)
            v,l=divmod(c.s,w)
            j=check_jump(m,w,(c.b2+c.delta)//2+v,l)
            assert j
            real[j]+=1
    print('Interval cases:',sum(counts.values()),dict(counts),'from minima:',sum(real.values()),dict(real))


def run_checks(limit,edge):
    if not __debug__:
        raise RuntimeError("Run without -O")
    stats = Counter()
    plus = 0
    for k in range(1,limit+1):
        for h in range(1,k+1):
            d,n = minimum(k,h)
            if k%h==0:
                tag = 'divisible'
                assert n==d*k+k//h+1+(k-k//h)%2
            else:
                c = Case(k,h)
                assert c.n==n and c.d==d
                assert (n==2*k+1)==(8*h>=7*k+2)
                if c.w<=c.m+1:
                    tag = 'core'
                    assert check(core(k,h),k,h)==n  # older, independent construction
                elif c.t==2:
                    tag = 'five-fill' if c.f else 'five-zero'
                elif c.t==3:
                    tag = 'seven'
                else:
                    tag = 'many'
                N = (2*c.t-1)*k*k+c.t*k-4*k*c.w-c.w
                raw = max(0,c.g+c.e,-(-N//(k+2*c.w)))
                assert c.f-raw in [0,1]
                plus += c.f-raw
            votes = construct(k,h)
            assert len(votes)==d and check(votes,k,h)==n
            stats[tag] += 1
    print('Full profiles through k =',limit,dict(stats),'extra parity steps',plus)
    for r in range(1,edge+1):
        for ell in range(8):
            k = 8*r+ell+2
            h = k-r
            assert check(construct(k,h),k,h)==2*k+1
    print('Five-voter boundary cases:',8*edge)


def frequencies(k):
    """Count the active lower bound as h runs from 1 through k. Exact integers."""
    if not __debug__ or k < 1:
        raise ValueError('Require k >= 1 and active assertions')
    cases = Counter()
    for h in range(1,k+1):
        t = (k+h-1)//h
        m = t*(k-(t-1)*h)
        w = k-m
        d = 2*t+1
        den = k+2*w
        N = (2*t-1)*k*k+t*k-(4*k+1)*w
        assert 2*N+den*(4*k+1) == d*k*(2*k+1)
        core = (2*t-1)*m+t-2*w+(m-t)%2
        f0 = max(0,core,-(-N//den))
        R = den*f0-N
        rho = ((k*(t-1)-w)//2-d*(k*(k-1)//2)+(f0+1)*w)%k
        # Test the original residue, the reduced parity test, and the strip
        # {Q/2} in (w/(k+2w),1/2] restricted to a positive mean branch.
        correction = R < 2*rho
        assert correction == (f0%2==1 and R<k)
        assert correction == (w>m+1 and N>0 and 2*w<N%(2*den)<=den)
        assert minimum(k,h)==(d,2*k+1+f0+correction)
        if w<=m+1:
            assert not correction and f0==core
            tag = 'core'
        elif N<=0:
            assert f0==0 and not correction
            tag = 'no extra names'
        else:
            tag = 'mean + one' if correction else 'mean only'
        cases[tag] += 1
    assert sum(cases.values()) == k
    print(k, dict(cases), 'correction fraction', cases['mean + one']/k)
    return cases


def residue_count(h,r,check=False):
    """Number of eventual corrections per (3h-2r)^2 values of a, k=ah+r."""
    if not 1 <= r <= h:
        raise ValueError('Require 1 <= r <= h')
    if 2*r >= h:
        return 0
    L = 3*h-2*r
    A = 2*h*h
    B = h*(8*r-3*h+1)
    C = 2*r*(3*r-h+1)
    U = (B*L-A*r)//2
    V = C*L*L-2*U*r
    scale = L**3
    Z = r*(r+1)*scale-r*V
    assert B%2 == 0 and Z>0
    def polynomial(a):
        return A*(L*a)**2+2*U*L*a+V  # L^3 times P(a)
    g = gcd(U,L)
    step = 2*g*L**2
    low = 2*(h-r)*L**2
    hits = 0
    for j in range(L):
        z = polynomial(j)%step
        hits += g*((z-low)//step-(z-scale)//step)
    assert abs(2*hits-h*L) <= 2*g*L
    if check:
        # The bound on a clears both the ceiling and the strict inequality.
        start = max(r+2,Z+r*scale+1)
        tally = 0
        for a in range(start,start+L**2):
            k,t = h*a+r,a+1
            w = (h-r)*a
            N = (2*t-1)*k*k+t*k-(4*k+1)*w
            D = k+2*w
            assert N*scale == D*polynomial(a)+Z and N>0
            f0 = -(-N//D)
            expected = low <= polynomial(a)%(2*scale) < scale
            assert expected == (f0%2==1 and f0*D-N<k)
            assert minimum(k,h)==(2*t+1,2*k+1+f0+expected)
            tally += expected
        assert hits == tally
    return hits


def cap_density(h,check=False):
    """Exact rational density among k=1,2,... at a fixed multiplicity cap."""
    from fractions import Fraction
    if h<1 or not __debug__:
        raise ValueError('Require h >= 1 and active assertions')
    return sum((Fraction(residue_count(h,r,check),h*(3*h-2*r)**2)
                for r in range(1,(h+1)//2)),Fraction())


def check_densities(limit):
    count = 0
    for h in range(1,limit+1):
        assert 0 <= cap_density(h,True) <= 1
        count += sum((3*h-2*r)**2 for r in range(1,(h+1)//2))
    assert residue_count(3,1)==11
    assert residue_count(72,12)==192**2 and residue_count(80,20)==0
    for a in list(range(3,500))+[10**100]:
        k = 72*a+12
        assert minimum(k,72)==(2*a+3,2*k+1+54*a*a-48*a)
    print('Eventual period checks through h =',limit,'direct comparisons',count)


if __name__=='__main__':
    from argparse import ArgumentParser
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--limit',type=int,default=40)
    parser.add_argument('--edge',type=int,default=40)
    parser.add_argument('--intervals',type=int,default=12)
    parser.add_argument('--frequencies',type=int,nargs='+',metavar='K')
    parser.add_argument('--caps',type=int,nargs='+',metavar='H')
    parser.add_argument('--periods',type=int,metavar='H')
    parser.add_argument('--example',nargs=2,metavar=('K','H'),type=int)
    args = parser.parse_args()
    if args.periods:
        check_densities(args.periods)
    elif args.caps:
        for h in args.caps:
            value = cap_density(h)
            print('cap',h,'limiting density',float(value))
    elif args.frequencies:
        for k in args.frequencies:
            frequencies(k)
    elif args.example:
        k,h = args.example
        votes = construct(k,h)
        print('d, n =',minimum(k,h))
        for row in votes:
            print(' '.join(row))
        check(votes,k,h,True)
    else:
        check_intervals(args.intervals)
        run_checks(args.limit,args.edge)
