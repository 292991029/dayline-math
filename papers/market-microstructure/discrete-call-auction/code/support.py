"""给定 x3、x4 与原虚拟快照后的精确联合支持集。Python 3.10+，无外部依赖。

价格均为相对原虚拟价的整数档。输入的买矩单位是手乘档，卖矩单位是股乘档。
side='buy' 要求 limit>=0，side='sell' 要求 limit<=0。size 按股，合法申报由调用者确认。
报价模型和末级同距方向必须前后一致。仅为冻结订单簿的离线数学计算。
"""
from dataclasses import dataclass, field
from fractions import Fraction
from itertools import product


def ceil_div(n, d):
    return -((-n) // d)


def moment_bounds(count, average, half_width, reference, tick="0.01", *,
                  closed_left=True, closed_right=True):
    """输入十进制字符串或有理数。count 为总手数或总股数，返回整数总价矩区间。"""
    values = average, half_width, reference, tick
    if type(count) is not int or count < 1 or any(isinstance(x, float) for x in values):
        raise ValueError("数量须为正整数，价格请使用十进制字符串或分数")
    p, e, p0, dx = map(Fraction, values)
    if e < 0 or dx <= 0:
        raise ValueError("误差半宽须非负，档宽须为正")
    l, r = count * (p - e - p0) / dx, count * (p + e - p0) / dx
    return (ceil_div(l.numerator, l.denominator) + int(not closed_left and l.denominator == 1),
            r.numerator // r.denominator - int(not closed_right and r.denominator == 1))


@dataclass(frozen=True, slots=True)
class Snapshot:
    J: int  # 原虚拟价以下的合法档数
    H: int  # 原虚拟价以上的合法档数
    h: int  # 一手对应的股数
    Q: int  # 原虚拟匹配量
    R: int  # 原虚拟卖余减买余
    Tb: int  # 买总量，股
    Ta: int  # 卖总量，股
    U: tuple[int, int]  # 买总价矩，手乘档
    V: tuple[int, int]  # 卖总价矩，股乘档
    previous: int = 0  # 前收相对原虚拟价，可正可负

    def __post_init__(self):
        if not all(type(x) is int for x in
                   (self.J, self.H, self.h, self.Q, self.R, self.Tb, self.Ta,
                    *self.U, *self.V, self.previous)):
            raise ValueError("快照字段须为整数")
        if (min(self.J, self.H, self.Ta, self.Tb) < 0 or self.h < 1 or self.Q <= 0
                or not -self.J <= self.previous <= self.H or len(self.U) != 2 or len(self.V) != 2):
            raise ValueError("检查合法档数、前收、匹配量及总量字段")


@dataclass(frozen=True, slots=True)
class Band:
    """闭区间中满足 (f-start) % step <= width 的整数。只用于 0<f<q。"""
    start: int
    end: int
    step: int
    width: int

    def includes(self, f):
        return self.start <= f <= self.end and (f - self.start) % self.step <= self.width

    def limits(self, q):
        """与 [1,q-1] 相交后的真实端点。首尾都要避开整手间隙。"""
        lo, hi = max(1, self.start), min(q-1, self.end)
        a, b = (lo-self.start) % self.step, (hi-self.start) % self.step
        if a > self.width:
            lo += self.step-a
        if b > self.width:
            hi -= b-self.width
        return (lo, hi) if lo <= hi else None

    def partial(self, q):
        end = min(self.end, q - 1)
        if self.width >= self.step - 1:
            yield from range(max(1, self.start), end + 1)
        else:
            for x in range(self.start, end + 1, self.step):
                yield from range(max(1, x), min(x + self.width, end) + 1)


@dataclass
class Answer:
    """zero、full 分别为零获配和满配时的可能全场价。部分获配必按限价。"""
    size: int
    limit: int
    zero: set[int] = field(default_factory=set)
    full: set[int] = field(default_factory=set)
    partial_bands: set[Band] = field(default_factory=set)
    bounds: tuple[int, int] | None = None  # None 表示原快照不相容

    def add_band(self, band):
        low, high = min(self.size, band.start), min(self.size, band.end)
        if self.bounds is not None:
            low, high = min(low, self.bounds[0]), max(high, self.bounds[1])
        self.bounds = low, high
        if band.limits(self.size) is not None:
            self.partial_bands.add(band)

    def has(self, fill, price):
        if type(fill) is not int or type(price) is not int:
            return False
        if fill == 0:
            return price in self.zero
        if fill == self.size:
            return price in self.full
        return (0 < fill < self.size and price == self.limit
                and any(b.includes(fill) for b in self.partial_bands))

    def pairs(self):
        """显式展开仅适合小例子。大单可直接查看 bounds、zero、full 或调用 has。"""
        ans = {(0, p) for p in self.zero} | {(self.size, p) for p in self.full}
        for b in self.partial_bands:
            ans.update((f, self.limit) for f in b.partial(self.size))
        return ans

    def gross_ticks(self, reference_ticks, *, filled_only=False):
        """总价上下界。原虚拟价以最小价位为单位，主板 A 股举例用分。无费税和滑点。"""
        if type(reference_ticks) is not int or reference_ticks <= 0 or reference_ticks+self.limit <= 0:
            raise ValueError("请传入正整数价位，并检查限价")
        amounts = [0] if self.zero and not filled_only else []
        amounts.extend(self.size*(reference_ticks+p) for p in self.full)
        for band in self.partial_bands:
            amounts.extend(f*(reference_ticks+self.limit) for f in band.limits(self.size))
        return (min(amounts), max(amounts)) if amounts else None


@dataclass(frozen=True, slots=True)
class _Side:
    n: int
    start: int
    H: int
    low: int
    high: int
    unit: int

    def valid(self):
        return (self.n >= 0 and (not self.n or self.start <= self.H)
                and max(self.low, self.n*self.start) <= min(self.high, self.n*self.H))

    def count(self, p):
        """不高于 p 的可变单位数量区间，未乘 unit。"""
        if p < self.start:
            return 0, 0
        if p >= self.H:
            return self.n, self.n
        return (max(0, ceil_div(self.n*(p+1) - self.high, p+1-self.start)),
                min(self.n, (self.n*self.H - self.low)//(self.H-p)))

    def first(self, p):
        """禁止低于 p 的位置，再求 p 上可用量。"""
        restricted = _Side(self.n, max(p, self.start), self.H, self.low, self.high, self.unit)
        return restricted.count(p) if restricted.valid() else None


@dataclass(frozen=True, slots=True)
class _Cut:
    at_zero: int  # 本侧在零档固定或至少预留多少个单位
    exact: bool
    t: int  # 正向至少从第几档才允许有单
    reserve: int  # 对侧在 t 至少预留多少个单位


@dataclass(frozen=True, slots=True)
class _Rule:
    previous: int
    quoted: bool
    high: bool

    def prefers(self, x, y):
        def key(p):
            return abs(p-self.previous), -p if self.high else p
        return key(x) < key(y)

    def reflected(self):
        return _Rule(-self.previous, self.quoted, not self.high)

    def interior(self, l, r, has_left, has_right):
        """逐档模型的非相邻并列区间，去掉残差非零的端点再取距前收最近的档。"""
        return max(l + int(has_left), min(r - int(has_right), self.previous))


def _cuts(H, R, u, v, rule):
    # 本方向严格优价量尚有空间，或恰好用足。后者才需要比较另一候选。
    yield _Cut(max(0, (-R)//u + 1), False, 1, 0)
    if H == 0 or R > 0 or R % u:
        return
    for t in range(1, H+1):
        need = ceil_div(-R + int(rule.prefers(t, 0)), v)
        yield _Cut((-R)//u, True, t, need)
        if not rule.quoted or need == 0:
            break


@dataclass(frozen=True, slots=True)
class _Case:
    buy: _Side
    ask: _Side
    beta: int  # R 加零档预留买量
    b0: int  # 零档预留买量
    at: int  # ask.start 档预留卖量
    rule: _Rule

    def ask_before(self, p):
        return self.at if self.ask.start <= p else 0


def _cases(s, sell, quoted, high):
    """把负价段消去。卖单先反射价格，再交换两侧及单位。"""
    J, H, R, u, v, Tb, Ta, U, V = s.J, s.H, s.R, s.h, 1, s.Tb, s.Ta, s.U, s.V
    rule = _Rule(s.previous, quoted, high)
    if sell:
        J, H, R, u, v, Tb, Ta = H, J, -R, v, u, Ta, Tb
        U, V = (-V[1], -V[0]), (-U[1], -U[0])
        rule = rule.reflected()
    D, S = s.Q + max(-R, 0), s.Q + max(R, 0)
    if (D % u or S % v or Tb % u or Ta % v or Tb < D or Ta < S
            or U[0] > U[1] or V[0] > V[1] or (not J and Tb > D) or (not H and Ta > S)):
        return
    n, z, m, a = D//u, (Tb-D)//u, S//v, (Ta-S)//v
    for left, right in product(_cuts(J, -R, v, u, rule.reflected()), _cuts(H, R, u, v, rule)):
        if quoted and not R and left.exact and right.exact:
            continue
        if left.reserve > z or left.at_zero > m or right.reserve > a or right.at_zero > n:
            continue
        b = _Side(n - right.at_zero, right.t if right.exact else 0, H,
                  U[0] + left.t*z, U[1] + J*(z-left.reserve) + left.t*left.reserve, u)
        turn = right.t*right.reserve
        ask = _Side(a - right.reserve, right.t, H,
                    V[0] + (left.t if left.exact else 0)*(m-left.at_zero) - turn,
                    V[1] + J*(m-left.at_zero) - turn, v)
        if b.valid() and ask.valid():
            b0 = u*right.at_zero
            yield _Case(b, ask, R+b0, b0, v*right.reserve, rule)

@dataclass(frozen=True, slots=True)
class _Line:
    """单个整数变量 z 的一次式 b + m*z。"""
    b: int
    m: int = 0

    def __add__(self, other):
        if isinstance(other, int):
            return _Line(self.b + other, self.m)
        return _Line(self.b + other.b, self.m + other.m)

    __radd__ = __add__

    def __neg__(self):
        return _Line(-self.b, -self.m)

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, k):
        return _Line(self.b*k, self.m*k)

    __rmul__ = __mul__

    def ceil(self, d):
        if self.m % d:
            raise ArithmeticError("计数步长未保留整手约束")
        return _Line(ceil_div(self.b, d), self.m//d)


@dataclass(slots=True)
class _Domain:
    lo: int
    hi: int

    def require(self, expr):
        """把 expr>=0 交入当前整数区间。"""
        if expr.m > 0:
            self.lo = max(self.lo, ceil_div(-expr.b, expr.m))
        elif expr.m < 0:
            self.hi = min(self.hi, expr.b//(-expr.m))
        elif expr.b < 0:
            self.hi = self.lo - 1
        return self.lo <= self.hi


@dataclass(slots=True)
class _Edge:
    lower: list[_Line]
    upper: list[tuple[_Line, int]]
    unit: int
    fixed: int

    def room(self, domain, floor):
        return all(domain.require(num-den*floor) for num, den in self.upper)

    def can_win(self, other, ties, domain):
        box = _Domain(domain.lo, domain.hi)
        for line in self.lower:
            required = (self.unit*line + self.fixed - other.fixed + int(not ties)).ceil(other.unit)
            if not other.room(box, required):
                return False
        return True


def _edge(box, side, l, r, i, left, positive, reserve, fixed=0):
    """i 个单位在左段。拆出目标端点上的可变数量，必要时给另一端预留一个单位。"""
    if fixed and not positive:
        return None
    a, H = side.start, side.H
    j = side.n - i
    total = 0
    if reserve:
        if left:
            j, total = j-1, r
        else:
            if l < a:
                return None
            i, total = i-1, l
    if not box.require(i) or not box.require(j) or (l < a and not box.require(-i)):
        return None
    low, high = side.low-total, side.high-total
    minimum, maximum = a*i + r*j, l*i + H*j
    if not box.require(maximum-low) or not box.require(high-minimum):
        return None
    lo = [_Line(int(positive and not fixed))]
    hi = [] if positive else [(_Line(0), 1)]
    if left:
        hi.append((i, 1))
        if a < l:
            lo.append(low-maximum+i)
            hi.append((high-minimum, l-a))
        else:
            lo.append(i)
    else:
        hi.append((j, 1))
        if r < H:
            lo.append(minimum+j-high)
            hi.append((maximum-low, H-r))
        else:
            lo.append(j)
    edge = _Edge(lo, hi, side.unit, fixed)
    return edge if all(edge.room(box, line) for line in lo) else None


def _gap(case, k, q, l, r, prices):
    """满配时，跨过无报价内档的候选区间。一次式变量是左段中整手侧的手数。"""
    b, a, rule = case.buy, case.ask, case.rule
    volume = q - case.beta - case.at
    if volume < 0 or l < b.start:
        return
    if rule.quoted or r == l+1:
        if l in prices and r in prices:
            return
    else:
        p1 = rule.interior(l, r, False, False)
        p2 = rule.interior(l, r, True, True)
        if p1 in prices and p2 in prices:
            return
    z = _Line(0, 1)
    if a.unit == 1:
        i, j = z, volume-b.unit*z
    else:
        i, j = volume-a.unit*z, z
    for bp, ap in product((False, True), repeat=2):
        need_l = l > 0 and not bp and not (case.at and l == a.start)
        need_r = r < k and not ap
        domain = _Domain(0, volume//max(b.unit, a.unit))
        buy = _edge(domain, b, l, r, i, True, bp, need_r, case.b0 if l == 0 else 0)
        if buy is None:
            continue
        ask = _edge(domain, a, l, r, j, False, ap, need_l)
        if ask is None:
            continue
        if not rule.quoted and r > l+1:
            prices.add(rule.interior(l, r, bp, ap))
        else:
            first = rule.prefers(l, r)
            if l not in prices and buy.can_win(ask, first, domain):
                prices.add(l)
            if r not in prices and ask.can_win(buy, not first, domain):
                prices.add(r)


def _zero(case, k, q, prices):
    """零获配。r 为第一个正档报价，左右端差分别为新买加可能的原价旧买、r 档旧卖。"""
    if case.beta:
        return
    b, a, rule = case.buy, case.ask, case.rule
    last = a.start if case.at else a.H
    for r in range(max(k, a.start), last+1):
        br, ar = b.first(r), a.first(r)
        if br is None or ar is None:
            continue
        if r == k:
            if br[1] and not (ar[0] or case.at):
                prices.add(k)
            continue
        low = max(ar[0], int(not br[1] and not case.at))
        if low > ar[1]:
            continue
        left = q + (case.b0 if not k else 0)
        for units in (low, ar[1]):
            right = case.at + units*a.unit
            if not rule.quoted and r > k+1:
                prices.add(rule.interior(k, r, True, right > 0))
            else:
                prices.add(k if left < right or (left == right and rule.prefers(k, r)) else r)


def _full(case, k, q, prices):
    """严格跨越、限价上恰好满配，以及相邻或不相邻的并列。"""
    b, a = case.buy, case.ask
    c0, c1 = b.count(k-1)
    fixed = case.beta
    max_at = case.ask_before(k) + a.unit*a.count(k)[1]
    min_before = case.ask_before(k-1) + a.unit*a.count(k-1)[0]
    if max(c0, ceil_div(q-fixed-max_at, b.unit)) <= min(c1, (q-1-fixed-min_before)//b.unit):
        prices.add(k)
    x = [tuple(fixed + case.ask_before(p) + b.unit*c + a.unit*d
               for c, d in zip(b.count(p), a.count(p))) for p in range(k)]
    for p, (_, maximum) in enumerate(x):
        if (not p or x[p-1][0] < q) and maximum > q:
            prices.add(p)
    if len(prices) == k+1:
        return
    for l, (low, high) in enumerate(x):
        if not low <= q <= high or l < b.start:
            continue
        for r in range(l+1, k+1):
            if x[r-1][0] > q:
                break
            _gap(case, k, q, l, r, prices)


def _solve(case, k, q, R, out):
    if not k:
        f = min(q, max(0, R))
        out.add_band(Band(f, f, 1, 0))
        if f == q:
            out.full.add(0)
        elif f == 0:
            if case.beta:
                out.zero.add(0)
            else:
                _zero(case, 0, q, out.zero)
        return
    if case.beta > q:
        out.add_band(Band(q, q, 1, 0))
        out.full.add(0)
        return
    b, a = case.buy, case.ask
    cl, ch = b.count(k-1)
    dl, dh = a.count(k)
    base = case.beta + case.ask_before(k)
    start = base + b.unit*cl + a.unit*dl
    end = base + b.unit*ch + a.unit*dh
    width = dh-dl if a.unit == 1 else ch-cl
    out.add_band(Band(start, end, max(b.unit, a.unit), width))
    if start == 0:
        _zero(case, k, q, out.zero)
    if end >= q and len(out.full) < k+1:
        _full(case, k, q, out.full)


def _rules(s, mode, tie):
    if mode not in ("dense", "quoted", "union") or tie not in ("low", "high", "either"):
        raise ValueError("检查候选价格模型和末级裁决方向")
    choices = (False, True) if mode == "union" else (mode == "quoted",)
    directions = (False, True) if tie == "either" and s.previous else (tie == "high",)
    return product(choices, directions)


def compatible(s, *, tie="either"):
    """返回所有能解释旧快照的模型，不需要假设任何追加订单。"""
    return {"quoted" if quoted else "dense"
            for quoted, high in _rules(s, "union", tie)
            if next(_cases(s, False, quoted, high), None) is not None}


def support(s, limit, size, *, side="buy", mode="union", tie="either"):
    """返回压缩联合支持集，输入价为相对虚拟价的有符号档位。

    mode 取 dense、quoted、union。tie 取 low、high、either，在真实价格方向上解释。
    either 合并固定取高与固定取低的结果，每次都要求旧簿与追加后使用同一规则。
    """
    if side not in ("buy", "sell"):
        raise ValueError("检查方向")
    sell = side == "sell"
    if type(limit) is not int or type(size) is not int:
        raise ValueError("限价档位和股数须为整数")
    k = -limit if sell else limit
    if size < 1 or (not sell and size % s.h) or not 0 <= k <= (s.J if sell else s.H):
        raise ValueError("仅支持原虚拟价或更积极的合法限价，买入须按整手")
    out = Answer(size, limit)
    for quoted, high in _rules(s, mode, tie):
        for case in _cases(s, sell, quoted, high):
            _solve(case, k, size, -s.R if sell else s.R, out)
    if sell:
        out.full = {-p for p in out.full}
        out.zero = {-p for p in out.zero}
    return out
