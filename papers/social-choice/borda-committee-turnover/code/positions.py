"""Independent positional model for spot checks. Requires SciPy, not the proof.

The solver does not use the size formula or any prescribed ballot blocks.
Variables count positions, conditioned on the position of D. The tightened
models also use the elementary sum of the closest allowed score levels.
"""
from collections import Counter


def model(k,h,n,d,seconds=30,mode='exact'):
    if mode not in {'plain','exact','restrict','relax'}:
        raise ValueError('Unknown position model')
    if not __debug__:
        raise RuntimeError('Run without -O')
    import numpy as np
    from scipy.optimize import milp, Bounds, LinearConstraint
    from scipy.sparse import coo_matrix

    lo,hi,kind = [],[],[]
    ii,jj,entries,lows,highs = [],[],[],[],[]
    cap = d*(n-1)
    def var(upper,integer=1):
        lo.append(0)
        hi.append(upper)
        kind.append(integer)
        return len(lo)-1

    def con(terms,lb,ub):
        for j,a in terms:
            if a:
                ii.append(len(lows))
                jj.append(j)
                entries.append(a)
        lows.append(lb)
        highs.append(ub)

    def equal(terms,b=0):
        con(terms,b,b)

    if mode=='relax':
        # A relaxation retaining only totals by committee, the voter counts for D,
        # both cutoff scores, and the capacity of each score within each committee.
        v = [var(d) for _ in range(n)]
        equal([(a,1) for a in v],d)
        x = {(i,q,s):var(d) for i in range(2) for q in range(n) for s in range(n) if q!=s}
        for q in range(n):
            for i in range(2):
                equal([(x[i,q,s],1) for s in range(n) if s!=q]+[(v[q],-k)])
            for s in range(n):
                if s!=q:
                    con([(x[i,q,s],1) for i in range(2)]+[(v[q],-1)],-d,0)
        gap = sum(a//h for a in range(k))
        for post in (0,1):
            cut = var(cap)
            for i in range(2):
                scores = [(a,s-post*int(s>q)) for (j,q,s),a in x.items() if j==i]
                direction = 1 if i==post else -1
                con([(a,direction*s) for a,s in scores]+[(cut,-k*direction)],
                    gap+k*int(i!=post),k*cap)
            if not post:
                con([(z,q) for q,z in enumerate(v)]+[(cut,-1)],-cap,-1)
    else:
        # Number D last among the names, and count positions from the bottom.
        people = range(n-1)
        spots = range(n)
        v = [var(d) for _ in spots]
        equal([(z,1) for z in v],d)
        x = {(i,q,s):var(d) for i in people for q in spots for s in spots if q!=s}
        for q in spots:
            for i in people:
                equal([(x[i,q,s],1) for s in spots if s!=q]+[(v[q],-1)])
            for s in spots:
                if s!=q:
                    equal([(x[i,q,s],1) for i in people]+[(v[q],-1)])
        for post in (0,1):
            n1 = n-post
            points = [var(cap,0) for _ in range(n1)]
            for i in people:
                equal([(x[i,q,s],s-post*int(s>q)) for q in spots for s in spots if q!=s]+
                      [(points[i],-1)])
            if not post:
                equal([(v[q],q) for q in spots]+[(points[-1],-1)])
            # WLOG the initial scores are sorted inside A,B and the ordinary extras.
            if not post:
                for a,b in [(0,k),(k,2*k),(2*k,n-1)]:
                    for i in range(a+1,b):
                        con([(points[i-1],1),(points[i],-1)],0,cap)
            winners = set(range(post*k,(post+1)*k))
            for i in winners:
                for j in range(n1):
                    if j not in winners:
                        con([(points[i],1),(points[j],-1)],1,cap)
            if mode=='restrict':
                # An optional sufficient subfamily for h=k-1. Keep D and any filler
                # strictly below both committees, and forbid an all-tie in each.
                assert h==k-1 and n-2*k<=h
                for i in range(2*k):
                    for j in range(2*k,n1):
                        con([(points[i],1),(points[j],-1)],1,cap)
                for a in (0,k):
                    con([(points[a],1),(points[a+k-1],-1)],1,cap)
                continue
            # Sort all candidates and enforce z_j >= z_{j+h}+1. This includes D.
            z = [var(cap,0) for _ in range(n1)]
            for j in range(n1):
                if j:
                    con([(z[j-1],1),(z[j],-1)],0,cap)
                if j>=h:
                    con([(z[j-h],1),(z[j],-1)],1,cap)
            if mode!='plain':
                # Strengthen the LP relaxation. Score sums within each sorted segment
                # are unchanged by sorting; the opposing committee also obeys the cap.
                equal([(j,1) for j in z],d*n1*(n1-1)//2)
                equal([(z[j],1) for j in range(k)]+[(points[i],-1) for i in winners])
                gap = sum(a//h for a in range(k))
                rivals = set(range(2*k))-winners
                con([(points[i],1) for i in rivals]+[(z[k],-k)],-k*cap,-gap)
                con([(points[i],1) for i in winners]+[(z[k-1],-k)],gap,k*cap)
            for group,slots in [(winners,range(k)),(set(range(n1))-winners,range(k,n1))]:
                if not post and group==winners:
                    for i in group:
                        equal([(points[i],1),(z[i],-1)])
                    continue
                assignment = {(i,j):var(1) for i in group for j in slots}
                for i in group:
                    equal([(assignment[i,j],1) for j in slots],1)
                    for j in slots:
                        con([(z[j],1),(points[i],-1),(assignment[i,j],cap)],-cap,cap)
                        con([(z[j],1),(points[i],-1),(assignment[i,j],-cap)],-cap,cap)
                for j in slots:
                    equal([(assignment[i,j],1) for i in group],1)
    mat = coo_matrix((entries,(ii,jj)),shape=(len(lows),len(lo))).tocsr()
    res = milp(np.zeros(len(lo)),integrality=kind,bounds=Bounds(lo,hi),
               constraints=LinearConstraint(mat,lows,highs),
               options={'time_limit':seconds,'mip_rel_gap':0})
    if res.status==2:
        return False if mode!='restrict' else None
    if res.x is None or mode=='relax':
        return None
    vals = [round(a) for a in res.x]
    assert all(a<=s<=b for a,s,b in zip(lows,mat@vals,highs))
    rows = []
    for q in spots:
        remaining = {(i,s):vals[x[i,q,s]] for i in people for s in spots if s!=q}
        for _ in range(vals[v[q]]):
            owner = {}
            def augment(i,seen):
                for s in spots:
                    if s==q or s in seen or remaining[i,s]<=0:
                        continue
                    seen.add(s)
                    if s not in owner or augment(owner[s],seen):
                        owner[s] = i
                        return True
                return False
            for i in people:
                assert augment(i,set())
            for s,i in owner.items():
                remaining[i,s] -= 1
            owner[q] = n-1
            rows.append([owner[s] for s in reversed(spots)])
    assert len(rows)==d and all(sorted(row)==list(spots) for row in rows)
    # Independent score check by counting individual pairwise wins.
    for post in (0,1):
        scores = Counter({i:0 for i in range(n-post)})
        for row in rows:
            ballot = [i for i in row if i<n-post]
            for j,i in enumerate(ballot):
                for _ in ballot[j+1:]:
                    scores[i] += 1
        assert max(Counter(scores.values()).values())<=h
        order = sorted(scores,key=scores.get,reverse=True)
        assert set(order[:k])==set(range(k*post,k*(1+post)))
        assert scores[order[k-1]]>scores[order[k]]
    return True


if __name__=='__main__':
    from argparse import ArgumentParser
    parser = ArgumentParser(description=__doc__)
    parser.add_argument('--seconds',type=float,default=30)
    options = parser.parse_args()
    if not __debug__:
        raise RuntimeError('Run without -O')
    # The checking routine never uses the prediction to prune its search.
    from frontier import feasible
    results = Counter()
    for k,h,n,votes in [
        (1,1,3,[4,5,6,7,8]), (1,1,4,[3,4]), (2,2,5,[4,5,6,7,8]),
        (2,1,5,[8,9,10,11,12]), (3,2,7,[7,8,9,10]), (3,2,8,[6,7]),
        (3,2,9,[5,6]), (4,3,9,[6,7]), (4,3,10,[5,6]), (6,5,13,[6,7]),
        (7,6,16,[5,6]), (10,9,21,[6]), (10,9,22,[6])
    ]:
        for d in votes:
            modes = ['exact'] if k<=6 else ['relax','plain','restrict']
            if k==7:
                modes = ['relax','restrict','exact']
            for mode in modes:
                value = model(k,h,n,d,options.seconds,mode)
                if value is not None:
                    break
            prediction = feasible(k,h,n,d)
            assert value is None or value==prediction,(k,h,n,d,value,prediction)
            results[value] += 1
            print(k,h,n,d,mode,value,flush=True)
    print('Independent comparisons. None means inconclusive:',dict(results))
    if results[None]:
        raise SystemExit(2)
