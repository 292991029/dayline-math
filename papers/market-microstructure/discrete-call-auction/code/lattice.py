"""两种步长的有界和集。对同一偏移量下的多个矩形做精确去重和前缀计数。"""
from bisect import bisect_right
from collections import defaultdict
from dataclasses import dataclass
from math import gcd


def floor_sum(n, m, a, b):
    """sum((a*i+b)//m for i in range(n))，所有参数非负，m>0。"""
    ans = 0
    while True:
        x, a = divmod(a, m)
        y, b = divmod(b, m)
        ans += x*n*(n-1)//2 + y*n
        n, b = divmod(a*n+b, m)
        if not n:
            return ans
        a, m = m, a


def parts(lo, hi, period):
    """[lo,hi] 内取余和商的分段。余数用半开区间，商用闭区间。"""
    cuts = sorted({0, lo % period, (hi+1) % period, period})
    for x, end in zip(cuts, cuts[1:]):
        low, high = -((x-lo)//period), (hi-x)//period
        if low <= high:
            yield x, end, low, high


@dataclass(frozen=True, slots=True)
class Grid:
    offset: int
    u: int
    v: int
    il: int
    ih: int
    jl: int
    jh: int

    def __post_init__(self):
        if self.u < 1 or self.v < 1 or self.il > self.ih or self.jl > self.jh:
            raise ValueError("单位须为正，两个计数闭区间须非空")

    @property
    def start(self):
        return self.offset+self.u*self.il+self.v*self.jl

    @property
    def end(self):
        return self.offset+self.u*self.ih+self.v*self.jh

    def includes(self, amount):
        t, u, v = amount-self.offset, self.u, self.v
        g = gcd(u, v)
        if t % g:
            return False
        a, b = u//g, v//g
        residue = ((t//g)*pow(a, -1, b)) % b if b > 1 else 0
        lo = max(self.il, -((v*self.jh-t)//u))
        hi = min(self.ih, (t-v*self.jl)//u)
        return lo+(residue-lo) % b <= hi

    def cardinality(self):
        """单个矩形未经截断的不同值个数。"""
        g = gcd(self.u, self.v)
        a, b = self.u//g, self.v//g
        m, n = self.ih-self.il+1, self.jh-self.jl+1
        return m*n-max(0, m-b)*max(0, n-a)

    def holes(self):
        """未经 q 截断，返回（步长格内总缺口数，仅由计数上限产生的额外缺口数）。"""
        g = gcd(self.u, self.v)
        a, b = self.u//g, self.v//g
        m, n = self.ih-self.il+1, self.jh-self.jl+1
        return 1+(self.end-self.start)//g-self.cardinality(), max(0, -(m-b)*(n-a))

    def boxes(self):
        """x=i mod b，y=j mod a，h=floor(i/b)+floor(j/a)，均输出半开区间。"""
        g = gcd(self.u, self.v)
        a, b = self.u//g, self.v//g
        for x, x1, i, ii in parts(self.il, self.ih, b):
            for y, y1, j, jj in parts(self.jl, self.jh, a):
                yield x, x1, y, y1, i+j, ii+jj+1


def plane(rectangles, u, v, cap=None):
    """对半开矩形并集精确数点，可加 ux+vy<=cap。横向扫线，纵向维护并长。"""
    events = defaultdict(list)
    ends = set()
    for left, right, low, high in rectangles:
        events[left].append((low, high, 1))
        events[right].append((low, high, -1))
        ends.update((low, high))
    if not events:
        return 0
    ys = sorted(ends)
    mult = [0]*(4*len(ys))
    length = [0]*len(mult)
    last = len(ys)-1

    def update(a, b, sign, node=1, i=0, j=last):
        if a <= ys[i] and ys[j] <= b:
            mult[node] += sign
        else:
            mid = (i+j)//2
            if a < ys[mid]:
                update(a, b, sign, 2*node, i, mid)
            if b > ys[mid]:
                update(a, b, sign, 2*node+1, mid, j)
        if mult[node]:
            length[node] = ys[j]-ys[i]
        elif i+1 == j:
            length[node] = 0
        else:
            length[node] = length[2*node]+length[2*node+1]

    def prefix(y, node=1, i=0, j=last):
        if y <= ys[i]:
            return 0
        if y >= ys[j]:
            return length[node]
        if mult[node]:
            return y-ys[i]
        if i+1 == j:
            return 0
        mid = (i+j)//2
        if y <= ys[mid]:
            return prefix(y, 2*node, i, mid)
        return length[2*node]+prefix(y, 2*node+1, mid, j)

    total = 0
    xs = sorted(events)
    for x, end in zip(xs, xs[1:]):
        for e in events[x]:
            update(*e)
        if not length[1]:
            continue
        if cap is None:
            total += (end-x)*length[1]
            continue
        full = (cap-u*(end-1))//v+1
        top = (cap-u*x)//v+1
        total += (end-x)*prefix(full)
        # 斜线在整次扫描中单调下降，各次需要细查的 [full,top) 不相交。
        y, stop = max(full, ys[0]), min(top, ys[-1])
        while y < stop:
            z = min(stop, ys[bisect_right(ys, y)])
            if prefix(y+1) > prefix(y):
                total += z-y+floor_sum(z-y, u, v, cap-u*x-v*(z-1))
            y = z
    return total


class Rank:
    """同偏移、同步长的矩形并集。查询时只算两张斜切平面。"""
    def __init__(self, grids):
        rows = set(grids)
        if not rows or len({(b.offset, b.u, b.v) for b in rows}) != 1:
            raise ValueError("须提供至少一个且具有相同步长和偏移的矩形")
        first = next(iter(rows))
        self.u, self.v, self.offset = first.u, first.v, first.offset
        self.stride = self.u*self.v//gcd(self.u, self.v)
        self.low = min(b.start for b in rows)
        self.high = max(b.end for b in rows)
        self.boxes = {box for b in rows for box in b.boxes()}
        self.cuts = sorted({h for box in self.boxes for h in box[-2:]})
        self.volume, self.area = [0], []
        for h, end in zip(self.cuts, self.cuts[1:]):
            value = plane(self.layer(h), self.u, self.v)
            self.area.append(value)
            self.volume.append(self.volume[-1]+value*(end-h))
        self.total = self.volume[-1]

    def layer(self, h):
        return (box[:4] for box in self.boxes if box[4] <= h < box[5])

    def count(self, t):
        """未经截断的不同值中，<=t 的有几个。"""
        if t < self.low:
            return 0
        if t >= self.high:
            return self.total
        h = (t-self.offset)//self.stride
        limit = h-1
        p = bisect_right(self.cuts, limit)-1
        total = self.volume[p]+(limit-self.cuts[p])*self.area[p] if p >= 0 else 0
        for z in (h-1, h):
            total += plane(self.layer(z), self.u, self.v, t-self.offset-z*self.stride)
        return total

    def select(self, k):
        """按升序返回第 k 小的不同值，k 从 1 起。"""
        if not 1 <= k <= self.total:
            raise IndexError(k)
        lo, hi = self.low, self.high
        while lo < hi:
            m = (lo+hi)//2
            if self.count(m) >= k:
                hi = m
            else:
                lo = m+1
        return lo
