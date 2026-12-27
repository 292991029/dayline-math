"""任意双边委托单位的冻结簿反事实。仅使用本目录 lattice.py 和 support.py。
原快照的数量按股给，U、V 的矩按两侧各自单位数乘相对档位给。
"""
from dataclasses import dataclass, field
from functools import cached_property
from itertools import product
from math import gcd
from pathlib import Path
import sys

sys.dont_write_bytecode = True
sys.path.insert(0, str(Path(__file__).resolve().parent))
from lattice import Grid, Rank
from support import (Snapshot as _OldSnapshot, _Rule, _cuts, _Side, _Case, _Line,
                     _Domain, _edge, _zero, _rules, ceil_div, moment_bounds)


@dataclass(frozen=True, slots=True)
class Snapshot:
    J: int
    H: int
    u: int
    v: int
    Q: int
    R: int
    Tb: int
    Ta: int
    U: tuple[int, int]
    V: tuple[int, int]
    previous: int = 0

    def __post_init__(self):
        if type(self.v) is not int or self.v <= 0:
            raise ValueError("卖单位须为正整数")
        _OldSnapshot(self.J, self.H, self.u, self.Q, self.R, self.Tb,
                     self.Ta, self.U, self.V, self.previous)


@dataclass
class Answer:
    """grids 存截到试单量之前的线性量。调用者不要在计算后修改各集合。"""
    size: int
    limit: int
    zero: set = field(default_factory=set)
    full: set = field(default_factory=set)
    grids: set = field(default_factory=set)

    @cached_property
    def index(self):
        return Rank(self.grids) if self.grids else None

    @property
    def bounds(self):
        if not self.grids:
            return None
        return (min(self.size, min(b.start for b in self.grids)),
                min(self.size, max(b.end for b in self.grids)))

    def has(self, fill, price):
        if type(fill) is not int or type(price) is not int:
            return False
        if fill == 0:
            return price in self.zero
        if fill == self.size:
            return price in self.full
        return (price == self.limit and 0 < fill < self.size
                and any(b.includes(fill) for b in self.grids))

    def count(self, threshold=None):
        """不重复的可达获配量个数。给定整数 threshold 时限不超过它的量。"""
        if threshold is not None and type(threshold) is not int:
            raise ValueError("门槛须为整数")
        if not self.grids or (threshold is not None and threshold < 0):
            return 0
        if threshold is None or threshold >= self.size:
            return self.index.count(self.size-1)+int(bool(self.full))
        return self.index.count(threshold)

    def select(self, k):
        """第 k 小的不同可达获配量，k 从 1 起。"""
        if type(k) is not int or not 1 <= k <= self.count():
            raise IndexError(k)
        return min(self.size, self.index.select(k))

    @property
    def pair_count(self):
        return (self.count()+max(0, len(self.full)-1)+max(0, len(self.zero)-1))

    def pairs(self):
        """显式展开，按不同获配量输出。大额查询请用 count、has、select。"""
        pairs = {(0, p) for p in self.zero} | {(self.size, p) for p in self.full}
        for i in range(1+int(bool(self.zero)), self.count(self.size-1)+1):
            pairs.add((self.select(i), self.limit))
        return pairs

    def gross_ticks(self, reference_ticks, *, filled_only=False):
        if type(reference_ticks) is not int or reference_ticks <= 0 or reference_ticks+self.limit <= 0:
            raise ValueError("请传入正整数价位，并检查限价")
        money = [0] if self.zero and not filled_only else []
        money.extend(self.size*(reference_ticks+p) for p in self.full)
        first, last = 1+int(bool(self.zero)), self.count(self.size-1)
        if first <= last:
            money.extend(self.select(i)*(reference_ticks+self.limit) for i in (first, last))
        return (min(money), max(money)) if money else None


# 沿用基本模型 _cases、_full 的结构，卖方单位从 1 改为 s.v。
def _cases(s, sell, quoted, high):
    """把负价段消去。卖单先反射价格，再交换两侧及单位。"""
    J, H, R, u, v, Tb, Ta, U, V = s.J, s.H, s.R, s.u, s.v, s.Tb, s.Ta, s.U, s.V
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

def _gap(case, k, q, l, r, prices):
    """满配时，跨过无报价内档的候选区间。两个左段计数来自同一条丢番图直线。"""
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
    g = gcd(b.unit, a.unit)
    if volume % g:
        return
    m, n = b.unit//g, a.unit//g
    i0 = (volume//g)*pow(m, -1, n) % n if n > 1 else 0
    j0 = (volume-b.unit*i0)//a.unit
    if j0 < 0:
        return
    i, j = _Line(i0, n), _Line(j0, -m)
    for bp, ap in product((False, True), repeat=2):
        need_l = l > 0 and not bp and not (case.at and l == a.start)
        need_r = r < k and not ap
        domain = _Domain(0, j0//m)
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
    b, a = case.buy, case.ask
    if not k:
        f = min(q, max(0, R))
        out.grids.add(Grid(f, b.unit, a.unit, 0, 0, 0, 0))
        if f == q:
            out.full.add(0)
        elif not f:
            if case.beta:
                out.zero.add(0)
            else:
                _zero(case, 0, q, out.zero)
        return
    # 保留统一 offset=R。将预留数移入各自计数区间，避免各分支偏移不同。
    ib, ja = case.b0//b.unit, case.ask_before(k)//a.unit
    cl, ch = b.count(k-1)
    dl, dh = a.count(k)
    row = Grid(R, b.unit, a.unit, cl+ib, ch+ib, dl+ja, dh+ja)
    out.grids.add(row)
    if row.start == 0:
        _zero(case, k, q, out.zero)
    if case.beta > q:
        out.full.add(0)
    elif row.end >= q and len(out.full) < k+1:
        _full(case, k, q, out.full)


def support(s, limit, size, *, side="buy", mode="union", tie="either"):
    """双边正整数单位。买单须不低于原价，卖单须不高于原价。"""
    if side not in ("buy", "sell"):
        raise ValueError("检查方向")
    sell = side == "sell"
    if type(limit) is not int or type(size) is not int:
        raise ValueError("限价档位和股数须为整数")
    k = -limit if sell else limit
    if size < 1 or size % (s.v if sell else s.u) or not 0 <= k <= (s.J if sell else s.H):
        raise ValueError("仅支持不弱于原价且为本侧单位整数倍的试单")
    out = Answer(size, limit)
    for quoted, high in _rules(s, mode, tie):
        for case in _cases(s, sell, quoted, high):
            _solve(case, k, size, -s.R if sell else s.R, out)
    if sell:
        out.full = {-p for p in out.full}
        out.zero = {-p for p in out.zero}
    return out
