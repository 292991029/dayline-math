"""Independent finite review of the spectrum manuscript. Run with Python 3.10+."""
from fractions import Fraction
from itertools import permutations
from math import gcd


def allowed(k, h, n, d):
    """Test via distances from the two cutoffs. No inverse formula or constructor."""
    if k == 0:
        return True
    levels = 1 + (k-1)//h
    if n < 2*k+1 or d < 2*levels+1:
        return False
    if d == 2*levels+1:
        core = levels*(k-(levels-1)*h)
        if 2*((n-1)//2) < d*core + levels:
            return False
    distance = sum(i//h for i in range(k))
    penalty = 0 if d*n % 2 else (n if n == 2*k+1 else 1)
    return (2*n-1)*(k+2*distance) <= k*(d*(n-k-1)-penalty)


def signature(before, after, K):
    order = []
    for vals in (before, after):
        ids = sorted(range(len(vals)), key=vals.__getitem__, reverse=True)
        if vals[ids[K-1]] == vals[ids[K]]:
            return None
        order.append(ids[:K])
    if len(after) in order[0]:
        return None
    common = set(order[0]).intersection(order[1])
    cap = max(vals.count(x) for vals in (before, after) for x in vals)
    s = len(common)
    strict = (set(order[0][:s]) == common and order[0][:s] == order[1][:s]
              and all(vals[seq[i]] > vals[seq[i+1]]
                      for vals, seq in zip((before, after), order)
                      for i in range(min(s, K-1))))
    return K-s, cap, strict


def all_five():
    # The withdrawn name is fixed. Sort survivor pairs up to simultaneous
    # relabelling after EACH step. Each next ballot ranges over every labelling.
    # Pack 16*post-score + loss as a single integer, no carry for d <= 8.
    votes = [tuple(16*(i-int(i > row[4])) + int(i > row[4])
                   for i in row[:4]) for row in permutations(range(5))]
    states = {(0,0,0,0)}
    for d in range(1,9):
        states = {tuple(sorted((a+x,b+y,c+z,l+t))) for a,b,c,l in states
                  for x,y,z,t in votes}
        possible = set()
        for v in states:
            post = [x//16 for x in v]
            pre = [y+x%16 for x,y in zip(v,post)]
            pre.append(10*d-sum(pre))
            for K in range(1,4):
                sig = signature(pre, post, K)
                if sig:
                    k, cap, strict = sig
                    possible.add((K,k,cap,strict))
        for K in range(1,4):
            for h in range(1,6):
                target = {i for i in range(min(K,4-K)+1) if allowed(i,h,5,d)}
                for force in (False, True):
                    seen = {k for size,k,c,ok in possible if size == K and c <= h and (ok or not force)}
                    assert target == seen, (K,h,d,force,seen,target)
        print("5 names, votes and distinct states:",d,len(states),flush=True)


def profiles():
    import overlap  # Only the public functions under test
    cells = checked = 0
    for n in range(3,29):
        for d in range(1,18):
            for h in range(1,(n-1)//2+2):
                changes = [k for k in range((n-1)//2+1) if allowed(k,h,n,d)]
                for K in range(1,n-1):
                    subset = [k for k in changes if k<=min(K,n-1-K)]
                    assert subset == list(range(overlap.maximum(K,h,n,d)+1))
                    cells += 1
                    for k in subset:
                        if k and (n <= 13 or d in (3,5,6,7,8,9) and h <= 4) and K in {k,n-k-1,(n-1)//2}:
                            witness(overlap.construct(K,h,n,d,k),K,h,n,d,k)
                            checked += 1
    for k,h,d,n in [(4,1,9,41),(10,9,6,22),(7,6,6,16),(3,2,8,8),
                    (2,1,10,6),(2,2,6,6),(13,1,41,41),(11,6,6,35)]:
        assert allowed(k,h,n,d), (k,h,d,n)
        for K in range(k,n-k):
            witness(overlap.construct(K,h,n,d,k),K,h,n,d,k)
            checked += 1
    print("overlap cells, constructions:",cells,checked,flush=True)


def witness(rows,K,h,n,d,k):
    assert len(rows)==d
    names = sorted(set(rows[0])-{'D'}) + ['D']
    assert len(names) == n and all(sorted(r)==sorted(names) for r in rows)
    # Pairwise counts on the original ballots. Drop the last column for deletion.
    positions = list(zip(*([r.index(x) for x in names] for r in rows)))
    wins = [[sum(i<j for i,j in zip(u,v)) for v in positions] for u in positions]
    pre = list(map(sum,wins))
    post = [sum(w[:-1]) for w in wins[:-1]]
    changed, cap, strict = signature(pre, post, K)
    assert changed == k and cap <= h and strict
    for vals,labels in [(pre,'AC'),(post,'BC')]:
        winners = sorted(range(len(vals)),key=vals.__getitem__,reverse=True)[:K]
        assert {names[i] for i in winners} == {x for x in names if x[0] in labels}

def star_examples():
    # Prescribe a complete ranking before and after. Candidate N is D.
    count = 0
    for N in range(2,8):
        post = list(range(N))
        for pre in permutations(post):
            diff = [i-pre.index(i) for i in post]
            rows = [post+[N]]
            for sign in (-1,1):
                for j in range(1,1+max(sign*x for x in diff)):
                    group = [i for i,x in enumerate(diff) if sign*x>=j]
                    rest = [i for i in post if i not in group]
                    def pair(side,others):
                        return side+[N]+others if sign==1 else [N]+side+others
                    rows.extend([pair(group,rest),rest[::-1]+pair(group[::-1],[])])
            for copies in (1,2):
                for delete in (False,True):
                    active = N+1-int(delete)
                    scores = [sum(active-1-row.index(i)+int(delete and row.index(N)<row.index(i))
                                  for row in rows*copies) for i in range(active)]
                    target = post if delete else list(pre)+[N]
                    assert len(set(scores))==active
                    assert sorted(range(active),key=scores.__getitem__,reverse=True)==target
            count += 1
    print("strict order pairs up to relabelling:",count,flush=True)


def raw(k,h):
    t = 1+(k-1)//h
    full = (t-1)*h
    m = t*(k-full)
    L2 = (t-1)*((t-2)*h+2*(k-full))
    mu_k = k+L2
    d = 2*t+1
    slope = k*d-2*mu_k
    base = k*k*d-(4*k+1)*mu_k
    floor_core = (d*m+t+1)//2*2-2*k
    f = max(0,floor_core,-((base)//slope))
    return f%2==1 and base+f*slope<k


def arithmetic():
    import sharp
    assert raw(7,6) and sharp.minimum(7,6)==(5,17)
    assert sharp.minimum(228,72)==(9,799)
    assert sharp.minimum(3,2)==(5,13)
    assert allowed(5,4,13,5)
    for k in [7,11,13,14,999,1000,10000,100000,1000000]:
        hits = 0
        for h in range(1,k+1):
            chi = raw(k,h)
            t = 1+(k-1)//h
            w = (t-1)*(t*h-k)
            D = k+2*w
            # Compare two moving floors with the raw mean/core test.
            num = (2*t+1)*(2*k+1)*k-(4*k+1)*D
            assert num == 2*((2*t-1)*k*k+t*k-(4*k+1)*w)
            step = ((2*D-num)//(4*D)-(4*w-num)//(4*D)
                    if 2*w>k+1 and num>0 else 0)
            assert chi == step, (k,h,chi,step)
            hits += chi
        print("horizontal:",k,hits,flush=True)
    total = 0
    for h in range(1,34):
        density = Fraction()
        for r in range(1,(h-1)//2+1):
            L = 3*h-2*r
            # Recover P/2 by quadratic interpolation from the original mean gap.
            def N(a):
                k = a*h+r
                return (4*k+1)*(k+h*a*(a-1)+2*a*r)-(2*a+3)*k*k
            z = N(Fraction(-r,L))
            assert z>0
            c,b,a = [(N(i)-z)/(2*(L*i+r)) for i in range(3)]
            A = (a-2*b+c)/2
            B = b-c-A
            assert A==Fraction(h*h,L) and B*L**2==h*(8*r-3*h+1)*L//2-h*h*r
            # A full period far out, not the polynomial test for counting.
            # For nonintegral rational thresholds the distance is at least
            # 1/(2L^3). This choice also clears the slack comparison.
            start = (int(z)+r+5)*4*L**3
            count = 0
            for j in range(L**2):
                q = (A*j*j+B*j+c)%1
                chi = raw((start+j)*h+r,h)
                assert (Fraction(h-r,L)<=q<Fraction(1,2)) == chi
                count += chi
                total += 1
            g = gcd(h*h*r,L)
            assert abs(2*count-h*L)<=2*g*g
            # The reduced period consists of g translates of complete grids.
            M = L//g
            U = int(B*L**2)
            for j in range(g):
                linear = 2*h*h*j*M+U//g
                assert gcd(linear,M)==1
                assert len({(h*h*L*b+linear)*b % (M*M) for b in range(M*M)})==M*M
            P = L*L//g
            assert (2*A*P)%1==0 and (A*P*P+B*P)%1==0
            assert count == sharp.residue_count(h,r)
            density += Fraction(count,h*L**2)
        assert density == sharp.cap_density(h)
        if h==3:
            assert density==Fraction(11,147)
    print("vertical residues:",total,flush=True)
    # For primes > 3 the average grid error is at most 9/(8*h^2).
    primes = [h for h in range(5,212) if all(h%p for p in range(2,h))]
    for h in primes:
        main = sum(Fraction(1,2*(3*h-2*r)) for r in range(1,h//2+1))
        assert abs(sharp.cap_density(h)-main)*h*h <= Fraction(9,8)
    print("prime caps, exact grid bounds:",len(primes),flush=True)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    all_five()
    star_examples()
    arithmetic()
    profiles()
