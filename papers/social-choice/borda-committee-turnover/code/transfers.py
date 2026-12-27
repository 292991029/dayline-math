"""Four permutations for arbitrary consecutive integer costs (pure Python).

ring_rows(n, M, S) returns (cost, mark, offsets) on n rows. The four
columns permute range(n). Their centered sum on each row is cost - mark.
Costs are as equal as possible with sum S. Marks are 0, M, and at most
one nonzero remainder of S modulo M. All parameters are integers.
"""
from collections import Counter
from math import gcd


def residue_edges(M, types):
    """At most two types (step, count), each count strictly below M."""
    chains,cycles = [],[]
    for step,size in types:
        assert 0<=step<=M and 0<size<M
        period = M//gcd(M,step)
        reps,left = divmod(size,period)
        chains.append((step,left))
        cycles.append((step,reps,period))
    edges = []
    def edge(start,step):
        end = (start+step)%M
        edges.append((start,end,step,start+step-end))
        return end

    todo = [step for step,left in chains for _ in range(left)]
    rem = sum(todo)%M
    x = start = max(0,todo[-1]-rem) if rem else 0
    forbidden = {}
    for step,left in chains:
        if left:
            forbidden[step] = x%gcd(step,M)
            for _ in range(left):
                x = edge(x,step)
    if rem:
        u,y,c,_ = edges[-1]
        assert y==start+rem==u+c
        edges[-1] = (u,start,c,rem)
    else:
        assert x==start
    for step,reps,period in cycles:
        seeds = (i for i in range(M//period) if i!=forbidden.get(step))
        for _ in range(reps):
            x = next(seeds)
            for _ in range(period):
                x = edge(x,step)
    return edges


def two_pairs(n,edges):
    """Complete to a 2-regular bipartite multigraph, then alternate colors."""
    begin = Counter(u for u,v,_,_ in edges)
    assert begin==Counter(v for u,v,_,_ in edges) and max(begin.values())<=2
    for i in range(n):
        edges.extend([(i,i,None,None)]*(2-begin[i]))
    assert len(edges)==2*n
    adj = [[] for _ in edges]
    for side in (0,1):
        prev = {}
        for j,e in enumerate(edges):
            if e[side] in prev:
                a = prev[e[side]]
                adj[a].append(j)
                adj[j].append(a)
            else:
                prev[e[side]] = j
    color = [None]*(2*n)
    for j in range(2*n):
        if color[j] is not None:
            continue
        stack = [j]
        color[j] = 0
        while stack:
            i = stack.pop()
            for a in adj[i]:
                if color[a] is None:
                    color[a] = 1-color[i]
                    stack.append(a)
                assert color[a]!=color[i]
    rows = [[None]*4 for _ in range(n)]
    for layer in range(2):
        idx = [i for i in range(n) if color[i]!=layer]
        loops = iter(idx)
        for i,(u,v,c,mark) in enumerate(edges):
            if color[i]==layer:
                j = next(loops) if c is None else i
                rows[j][2*layer:2*layer+2] = (v,n-1-u)
    return [(c,mark,row) for (u,v,c,mark),row in zip(edges,rows)]


def crowded(M,x,b,y):
    """M+x rows, with 0<y<x<M. Costs are b and b+1 (y copies)."""
    assert 0<y<x<M and 0<=b<M
    n = M+x
    # First pair: a full translation of length M and x neutral rows.
    # Second pair: fill the x remaining rows with constant-cost edges.
    part = residue_edges(M,[(b,x)])
    free = iter(sorted(set(range(n))-{u for u,v,_,_ in part}))
    rows = []
    for i in range(M):
        wrap,j = divmod(i+b,M)
        z = next(free)
        rows.append((b,wrap*M,[x+j,M-1-i,z,n-1-z]))
    marks = [m for u,v,c,m in part]
    high = [0]*x
    first = list(range(x))
    r = b*x%M
    z = marks.index(r)  # if r=0, there is at least one zero since b<M
    def boost(ids,base):
        """Last row drops by len(ids)-1. Others gain one."""
        for i in ids[:-1]:
            high[i] = 1
        marks[ids[-1]] += len(ids)-1+high[ids[-1]]
        for j,i in enumerate(ids):
            first[i] = base+j

    if r+y<=M:
        sel = [i for i in range(x) if i!=z][:y]+[z]
        boost(sel,0)
    else:
        z2 = marks.index(0)
        sel = [i for i in range(x) if i not in (z,z2)][:y-1]
        count = M-r
        boost(sel[:count]+[z],0)
        high[z2] = 1
        boost(sel[count:]+[z2],count+1)
        sel += [z,z2]
    used = set(sel)
    for j,i in enumerate((i for i in range(x) if i not in used),len(used)):
        first[i] = j
    # Each chosen interval rotates its largest offset to the bottom.
    shift = [v+inc+old-new for v,inc,(_,_,_,old),new in zip(first,high,part,marks)]
    for i,(u,v,c,m) in enumerate(part):
        rows.append((b+high[i],marks[i],[shift[i],n-1-first[i],v,n-1-u]))
    return rows


def ring_rows(n,M,total):
    """Balance any total between 0 and n*M and concentrate it into marks."""
    if not (n>=M>=1 and 0<=total<=n*M):
        raise ValueError('Require n >= M >= 1 and 0 <= total <= n*M')
    b,high = divmod(total,n)
    full,rest = [],[]
    for step,num in ((b,n-high),(b+1,high)):
        q,size = divmod(num,M)
        full.extend([step]*q)
        if size:
            rest.append((step,size))
    if len(full)+len(rest)<=2*(n//M):
        edges = residue_edges(M,rest)
        for slot,step in enumerate(full,len(rest)):
            base = (slot//2)*M
            for i in range(M):
                carry,end = divmod(i+step,M)
                edges.append((base+i,base+end,step,carry*M))
        rows = two_pairs(n,edges)
    elif high>M:
        # Complement every entry along with its cost and mark.
        rows = [(M-c,M-t,[n-1-v for v in row])
                for c,t,row in crowded(M,n-M,M-1-b,n-high)]
    else:
        rows = crowded(M,n-M,b,high)
    assert len(rows)==n
    assert all(sorted(col)==list(range(n)) for col in zip(*(r for c,t,r in rows)))
    assert all(sum(r)-2*(n-1)==c-t and 0<=t<=M for c,t,r in rows)
    assert all(c in (b,b+1) for c,t,r in rows)
    assert sum(c for c,t,r in rows)==sum(t for c,t,r in rows)==total
    assert [t for c,t,r in rows if t not in (0,M)]==([total%M] if total%M else [])
    return rows


def corrections(n,M,A2):
    """Opposite sign for the larger outer group. A2 is twice the mark mass."""
    assert 0<=A2<=2*n and M*A2%2==0
    total = M*A2//2
    return [(2*t//M,c-total//n,[n-1-x for x in row])
            for c,t,row in ring_rows(n,M,total)]


def constant_pair(n,M,b):
    """Two columns if possible, otherwise None. Returns (mark, row) per row."""
    if not (n>=M>=1 and 0<=b<=M):
        raise ValueError('Require n >= M >= 1 and 0 <= b <= M')
    x = n%M
    if min(x,M-x,b,M-b)>1:
        return None
    target = []
    for base in range(0,n-x,M):
        target.extend(base+(i+b)%M for i in range(M))
    if x:
        base = n-x
        for i in range(x):
            if x==1 or b in (0,M):
                j = i
            elif b in (1,M-1):
                j = (i+(1 if b==1 else -1))%x
            else:
                assert x==M-1
                j = (i+b)%M
                if j==M-1:
                    j = b-1
            target.append(base+j)
    assert sorted(target)==list(range(n))
    rows = [(b+i-j,[j,n-1-i]) for i,j in enumerate(target)]
    assert all(0<=t<=M and sum(row)-(n-1)==b-t for t,row in rows)
    assert [t for t,row in rows if t not in (0,M)]==([b*x%M] if b*x%M else [])
    return rows


def test_pairs(limit):
    """Check all positive witnesses, and cross-check small n by enumeration."""
    from itertools import permutations
    count = 0
    for n in range(1,limit+1):
        if n<=8:
            possible = {tuple(sorted(y-x for x,y in enumerate(p)))
                        for p in permutations(range(n))}
        for M in range(1,n+1):
            for b in range(M+1):
                got = constant_pair(n,M,b) is not None
                if n<=8:
                    q,r = divmod(b*n,M)
                    diffs = [b-M]*q+([b-r] if r else [])+[b]*(n-q-bool(r))
                    assert got==(tuple(diffs) in possible)
                else:
                    target = Counter(i%M for i in range(n))
                    shifted = Counter((i+b)%M for i in range(n))
                    assert got==(sum((target-shifted).values())<=int(b*n%M!=0))
                count += 1
    return count


def test_all(limit):
    if not __debug__:
        raise RuntimeError('Run without -O')
    count = 0
    for n in range(1,limit+1):
        for M in range(1,n+1):
            for s in range(n*M+1):
                ring_rows(n,M,s)
                count += 1
    return count


if __name__=='__main__':
    from argparse import ArgumentParser
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--limit',type=int,default=20)
    args = parser.parse_args()
    print('Equal-cost two-column cases:',test_pairs(args.limit))
    print('All four-column cases:',test_all(args.limit))
