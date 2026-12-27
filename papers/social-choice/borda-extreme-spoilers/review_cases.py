"""Recount the examples directly from the ballot rows of the paper."""
from collections import Counter
from itertools import combinations
from pathlib import Path
import re

if not __debug__:
    raise RuntimeError("Run without -O so checks remain enabled.")
tex = Path(__file__).with_name("main.tex").read_text(encoding="utf-8-sig")


def score(profile, out=""):
    result = Counter()
    for vote, mult in profile.items():
        order = [name for name in vote if name != out]
        result.update({x: i*mult for i, x in enumerate(reversed(order))})
    return result


def compare(profile):
    return tuple(sum(n for row, n in profile.items() if row.index(x) < row.index(y))
                 for x, y in combinations("WABC", 2))


def difference(left, right):
    assert set(left) == set(right)
    return {x: right[x]-value for x, value in left.items()}


# Parse the actual 14-vote row and form the alternative multiset.
row, = re.findall(r"^14 & \\ball\{([^}]+)\}", tex, re.M)
first = Counter()
for term in row.split(" + "):
    *n, ballot = term.split()
    assert sorted(ballot) == sorted("WABC")
    first[ballot] += int(n[0]) if n else 1
old = Counter(["ABCW", "WBCA"])
new = Counter(["WABC", "BCAW"])
second = first - old + new
assert compare(old) == compare(new) == (1, 1, 1, 1, 1, 2)
assert compare(first) == compare(second) == (8, 7, 7, 10, 5, 9)
assert sum(first.values()) == sum(second.values()) == 14
assert (len(first), len(second)) == (5, 6)
for out in ("", "W", "A", "B", "C"):
    assert score(first, out) == score(second, out)
print("14 ballots, 5 vs 6 rankings. All counts and all five tallies agree.")

# The midpoint is realizable but the original winner survives removal of C.
swapped = Counter({v.translate(str.maketrans("AB", "BA")): n for v, n in first.items()})
for end in (first + first, swapped + swapped):
    for out in ("", "A", "B", "C"):
        leaders = score(end, out).most_common(2)
        assert leaders[0][1] > leaders[1][1]
        assert (leaders[0][0] == "W") == (out == "")
midpoint = first + swapped
assert compare(midpoint) == tuple((a+b)//2 for a,b in zip(
    compare(first+first), compare(swapped+swapped)))
assert score(midpoint, "C") == {"W":30, "A":27, "B":27}
print("Both endpoints pass. Midpoint after deleting C:", dict(score(midpoint, "C")))

before, after = Counter(["PURQAB"]), Counter(["URQABP"])
delta = {out: difference(score(before, out), score(after, out))
         for out in ("", "P", "Q", "R", "U")}
assert delta[""] == {x: (-5 if x == "P" else 1) for x in "ABPQRU"}
assert delta["Q"] == {x: (-4 if x == "P" else 1) for x in "ABPRU"}
assert not any(delta["P"].values())
assert delta[""]["Q"]-delta[""]["P"] == 6
assert delta["Q"]["P"]-delta["Q"]["U"] == -5
print("One shift, changes in x and y:", 6, -5)

# The fifth base column J_2 has r=2, a=b=0 and t=2.
rows = re.findall(r"^\\texttt\{([ABPQRU]{6})\}" + r" & (\d+)"*8 + r"\\\\$", tex, re.M)
assert len(rows) == 13
j2 = {z[0]: int(z[5]) for z in rows}
assert sum(j2.values()) == 315
post = score(j2, "P")
assert post["U"] == post["R"]
assert 2*post["U"]-post["A"]-post["B"] == 5
assert sorted((post["U"]-post["A"], post["U"]-post["B"])) == [2, 3]
print("J2, r=2, a=b=0, after P:", dict(sorted(post.items())))
print("All example checks passed.")
