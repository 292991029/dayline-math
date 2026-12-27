"""Shared three-column and divisible-cap ballot constructions."""

def require(ok, msg):
    if not ok:
        raise AssertionError(msg)


def three_columns(s, h):
    """k=s*h rows. Sums occupy s successive levels exactly h times each.

    Two columns are permutations of 0..k-1. When h is even and s odd, the
    third covers 0..k except k/2. Otherwise it too is a permutation.
    """
    k, l = s*h, h//2
    hole = int(h%2==0 and s%2==1)
    out = []
    if h%2:
        for i in range(h):
            j = (i+l)%h
            for t in range(s):
                out.append((s*i+t,s*j+t,s*(3*l-i-j)+s-1-t))
    else:
        q = (s+1)//2
        used = [0]*h
        for r in range(s):
            carry, target = divmod(r+q,s)
            for i in range(h):
                if hole and target==0:
                    # Remove the middle entry in a (2*l+1)-column Kotzig array.
                    t = i+1
                    y = (t+l)%(h+1)
                    u, v = 3*l-t-y, 2*l-y
                else:
                    u, v = i, (i//l)*l+l-1-i%l
                a = l+v-u-carry
                require(0<=a<h and used[a]<s, ("residue",s,h,r,i))
                out.append((s*a+used[a],s*u+r,k-1+hole-s*v-target))
                used[a] += 1
    ordinary = list(range(k))
    last = [i for i in range(k+hole) if not hole or i!=k//2]
    require([sorted(col) for col in zip(*out)]==[ordinary,ordinary,last],("columns",s,h))
    low = (3*k-s-2+hole)//2
    require(sorted(map(sum,out))==[low+i//h for i in range(k)], ("levels",s,h))
    return out


def balanced(s, h):
    """The minimum at d=2*s+1 with a multiplicity cap h before AND after."""
    k = s*h
    hole = int(h%2==0 and s%2==1)
    f = (2*s-1)*k+s+hole
    fill = [f"F{i}" for i in range(f)]
    a, b = [f"A{i}" for i in range(k)], [f"B{i}" for i in range(k)]
    points = three_columns(s,h)
    def block(names, axis):
        return [names[i] for i in sorted(range(k),key=lambda j:points[j][axis])]
    last_a, first_b = block(a,2),block(b,2)
    if hole:
        last_a.insert(k//2,fill[0])
        first_b.insert(k//2,fill[-1])
    rows = [fill[:f-hole]+first_b+["D"]+block(a,0),
            fill+block(b,0)+["D"]+block(a,1)]
    for _ in range(s-1):
        rows.extend([fill+b+["D"]+a,fill+b[::-1]+["D"]+a[::-1]])
    rows.append(["D"]+last_a+fill[hole:]+block(b,1))
    return [tuple(reversed(row)) for row in rows]
