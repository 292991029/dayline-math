"""直接在九人单票上检查加权不等式。仅 Python 3.10+ 标准库。
默认读取本目录的证书。也可以把完整证书文件所在目录作为唯一参数。
"""
from array import array
from collections import Counter
from fractions import Fraction
from itertools import combinations, permutations
from pathlib import Path
from time import perf_counter
import json
import sys

LOSERS = "123456"
OLD = "ABC"
TYPES = LOSERS + "Z"
EDGES = tuple(combinations(TYPES, 2))
ROOT = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent


def scan_ballots():
    votes = Counter()
    for row in (ROOT / "profile44.txt").read_text(encoding="ascii").splitlines():
        n, order = row.split()
        assert int(n) >= 1 and sorted(order) == list(LOSERS + OLD)
        votes[order] += int(n)
    assert sum(votes.values()) == 44
    outcome = []
    for out in "-" + LOSERS:
        live = (LOSERS + OLD).replace(out, "")
        # 按每对候选人的票面次序计分，每场均从原始票开始。
        scores = {x: sum(n for y in live if x != y for ballot, n in votes.items()
                         if ballot.index(x) < ballot.index(y)) for x in live}
        ranking = sorted(scores, key=scores.get, reverse=True)
        margin = scores[ranking[2]] - scores[ranking[3]]
        win = "".join(sorted(ranking[:3]))
        assert margin > 0 and (win == OLD if out == "-" else set(win) <= set(LOSERS))
        assert sum(scores.values()) == 44*len(live)*(len(live)-1)//2
        print(out, win, "gap", margin, "scores 123456ABC", [scores.get(k, "-") for k in LOSERS+OLD])
        if out != "-":
            outcome.append(win)
    return "-".join(outcome)


def orbits(tags):
    # 每行的赢家集合改记为互补的两个落选者，按十进制编码。
    possible = {i: list(combinations(LOSERS.replace(i, ""), 2)) for i in LOSERS}
    def encode(tag):
        rows = tag.split("-")
        assert len(rows) == 6
        number = 0
        for i, winners in zip(LOSERS, rows):
            assert len(winners) == 3 and winners == "".join(sorted(set(winners)))
            assert set(winners) <= set(LOSERS)-{i}
            rest = tuple(sorted(set(LOSERS)-set(winners)-{i}))
            number += 10**LOSERS.index(i)*possible[i].index(rest)
        return number

    # 相邻换名生成全部置换。低三位和高三位分表，避免逐顶点反复计算。
    maps = []
    for a, b in zip(LOSERS, LOSERS[1:]):
        def tr(x):
            return b if x == a else a if x == b else x
        digit = [[10**LOSERS.index(tr(i))*possible[tr(i)].index(tuple(sorted(map(tr, pair))))
                  for pair in possible[i]] for i in LOSERS]
        def part(start):
            return [digit[start][j % 10]+digit[start+1][j//10 % 10]+digit[start+2][j//100]
                    for j in range(1000)]
        maps.append((part(0), part(3)))

    seen = bytearray(10**6)
    histogram = Counter()
    for tag in tags:
        initial = encode(tag)
        assert seen[initial] == 0, ("duplicate orbit", tag)
        seen[initial] = 1
        queue = [initial]
        for code in queue:
            high, low = divmod(code, 1000)
            for p, q in maps:
                other = p[low] + q[high]
                if not seen[other]:
                    seen[other] = 1
                    queue.append(other)
        histogram[len(queue)] += 1
    assert 0 not in seen
    print("orbits", len(tags), "coverage", seen.count(1), "sizes", dict(sorted(histogram.items())))


def encode_cells(values):
    # 每个坐标保存一张单票的值。全程做大整数线性组合，最后检查绝对值界以排除进位。
    data = array("I", values)
    assert data.itemsize == 4 and len(data) == 60480
    if sys.byteorder == "big":
        data.byteswap()
    return int.from_bytes(data.tobytes(), "little")


def single_ballots():
    # ABC 的内部次序对原三人总分和每个落选者不重要，取 A 在 B 前、B 在 C 前。
    # 仍允许三名原委员与六名落选者任意交错。
    orders = []
    for places in combinations(range(9), 3):
        for rest in permutations(LOSERS):
            letters = list(rest)
            for j, x in zip(places, OLD):
                letters.insert(j, x)
            orders.append("".join(letters))
    assert len(orders) == len(set(orders)) == 60480
    unit = encode_cells([1]*len(orders))
    pairs = {}
    for x, y in EDGES:
        if y == "Z":
            vals = (sum(order.index(x) < order.index(t) for t in OLD) for order in orders)
        else:
            vals = (3*int(order.index(x) < order.index(y)) for order in orders)
        pairs[x, y] = encode_cells(vals)
        pairs[y, x] = 3*unit-pairs[x, y]

    # 得分逐场从实际缩短的票面位置重算。Z 处记 ABC 三人的分数和。
    scores = {}
    for out in "-"+LOSERS:
        live = [b.replace(out, "") for b in orders]
        top = len(live[0])-1
        for x in LOSERS.replace(out, ""):
            scores[out, x] = encode_cells(3*(top-b.index(x)) for b in live)
        scores[out, "Z"] = encode_cells(sum(top-b.index(t) for t in OLD) for b in live)

    # 每行 (v,b) 表示对真实选票求和后 sum(v) >= b，各项统一乘3。
    common = []
    for a, b in EDGES:
        common.extend(((pairs[a, b], 0), (pairs[b, a], 0)))
    for a, b, c in combinations(TYPES, 3):
        cyclic = pairs[a, b]+pairs[b, c]+pairs[c, a]
        common.extend(((cyclic-3*unit, 0), (6*unit-cyclic, 0)))
    assert len(common) == 112
    common.extend((scores["-", "Z"]-scores["-", x], 3) for x in LOSERS)
    diffs = {(d, x, y): (scores[d, x]-scores[d, y], 3)
             for d in LOSERS for x in LOSERS.replace(d, "") for y in TYPES if y not in (x, d)}
    def rows(tag):
        return common + [diffs[d, x, y] for d, won in zip(LOSERS, tag.split("-")) for x in won
                         for y in TYPES if y != d and y not in won]
    variables = [pairs[e]*(3 if "Z" in e else 1) for e in EDGES]+[3*unit]
    return unit, rows, variables


def weighted(rows, terms, unit, target=None):
    # 逐坐标原始绝对值上限 24。若打包后的整式等于 a * unit，
    # 则差向量的每一坐标绝对值小于 2**32，由逐位模运算知每一坐标均为零。
    assert terms and all(type(i) is type(w) is int and 0 <= i < len(rows) and w > 0 for i, w in terms)
    limit = 24*sum(w for _, w in terms)
    assert limit < 2**31
    total = sum(rows[i][0]*w for i, w in terms)
    rhs = sum(rows[i][1]*w for i, w in terms)
    a = total % (1 << 32)
    if target is None:
        assert 0 <= a <= limit and total == a*unit and rhs > 0
    else:
        # 特殊证书应逐单票等于 c*(该票是否 1 胜 2)，或反向。
        c, residue = divmod(9*rhs, 187)
        assert residue == 0 and 0 < c <= limit and total == c*target
        a = c
    return a, rhs


def check_tree(node, rows, unit, variables, depth=0):
    if "c" in node:
        assert set(node) == {"c"}
        a, b = weighted(rows, node["c"], unit)
        assert a == 0 and b > 0
        return [(depth, b//3)]
    assert set(node) == {"j", "k", "left", "right"}
    j, k = node["j"], node["k"]
    assert type(j) is type(k) is int and 0 <= j < len(variables)
    variable = variables[j]
    return (check_tree(node["left"], rows+[(-variable, -3*k)], unit, variables, depth+1)
            + check_tree(node["right"], rows+[(variable, 3*(k+1))], unit, variables, depth+1))


def all_r(exceptions, rows, unit, variables):
    pairs = json.loads((ROOT/"pair_bounds.json").read_text(encoding="ascii"))
    assert pairs.keys() == exceptions.keys() and len(pairs) == 2
    indicator, remainder = divmod(variables[0], 3)
    assert not remainder and EDGES[0] == ("1", "2")
    for name, lists in pairs.items():
        assert len(lists) == 2
        for terms, target in zip(lists, (indicator, unit-indicator)):
            c, rhs = weighted(rows(name), terms, unit, target)
            print("direct pair inequality", name, c//3, "N >=", rhs//3, "r")
    def d(r):
        return 2*((187*r+8)//9)
    first = "234-134-125-356-126-123"
    for base in (2, 3, 5, 6, 9):
        seq = []
        for line in (ROOT / f"base{base}.txt").read_text(encoding="ascii").splitlines():
            multiplicity, ballot = line.split()
            assert int(multiplicity) > 0 and sorted(ballot) == list(TYPES)
            seq.extend([ballot]*int(multiplicity))
        assert len(seq) == d(base)
        full = [b.replace("Z", OLD if i < len(seq)//2 else OLD[::-1]) for i, b in enumerate(seq)]
        margins = []
        for out, committee in zip("-"+LOSERS, [OLD] + first.split("-")):
            score = Counter()
            for ballot in full:
                for points, x in enumerate(reversed(ballot.replace(out, ""))):
                    score[x] += points
            outsiders = set(score)-set(committee)
            margin = min(score[x]-score[y] for x in committee for y in outsiders)
            assert margin >= base, (base, out, margin)
            margins.append(margin)
        print("seed", base, len(seq), "minimum margins", margins)
    # 2 至 10 各覆盖一个模 9 余数。d(r+9)=d(r)+374 对所有正整数成立。
    blocks = ((2,), (3,), (2, 2), (5,), (6,), (5, 2), (5, 3), (9,), (5, 5))
    for r, block in enumerate(blocks, 2):
        assert sum(block) == r and sum(d(x) for x in block) == d(r)
    print("seed totals 2..10", [d(r) for r in range(2, 11)])


def run():
    witness = scan_ballots()
    duals = {}
    for line in (ROOT / "duals.txt").read_text(encoding="ascii").splitlines():
        name, *entries = line.split()
        assert name not in duals
        duals[name] = [tuple(map(int, s.split(":"))) for s in entries]
    orbits(duals)
    unit, rows, variables = single_ballots()
    contradicted, finite, remaining = 0, Counter(), {}
    for name, terms in duals.items():
        constraints = rows(name)
        assert len(constraints) == 172
        a, b = weighted(constraints, terms, unit)
        if not a:
            contradicted += 1
        elif b > 43*a:
            finite[Fraction(b, a)] += 1
        else:
            remaining[name] = Fraction(b, a)
    print("impossible", contradicted, "finite lower bounds", sum(finite.values()),
          "minimum", min(finite), "exceptions", remaining)
    assert min(finite) > 42 and set(remaining.values()) == {Fraction(374, 9)}
    all_r(remaining, rows, unit, variables)
    assert witness in remaining
    for proof in json.loads((ROOT / "branches.json").read_text(encoding="ascii")):
        name = proof["graph"]
        assert proof["bound"] == 43 and proof["mode"] == 0 and name in remaining
        remaining.pop(name)
        leaves = check_tree(proof["proof"], rows(name)+[(-3*unit, -3*43)], unit, variables)
        print("leaves", name, "(depth, contradiction)", leaves)
    assert not remaining
    print("exact minimum 44 for r=1 and 2*ceil(187*r/9) for all r>=2")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("请勿使用 -O")
    start = perf_counter()
    run()
    print(f"elapsed {perf_counter()-start:.3f} s")
