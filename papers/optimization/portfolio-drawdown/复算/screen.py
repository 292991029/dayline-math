"""冻结的季度档案筛选。只读显式传入的文件，摘要和阈值沿用原研究。"""
import gzip
import hashlib
import json
import re
import unicodedata
from collections import Counter, defaultdict

DIGEST = "6ce8ec18697beefec5f3327c56029932132bc0d1b09463bcacce64bd551d5cdc"
GRID = [100 * (t // 60) + t % 60 for start in (570, 780)
        for t in range(start + 5, start + 121, 5)]
def check(condition, message):
    if not condition:
        raise ValueError(message)


def risk(name):
    s = "".join(unicodedata.normalize("NFKC", name).upper().split())
    return not s or "ST" in s or "退" in s or "�" in s or re.fullmatch(r"[0-9().-]+", s)


def issue(q, bars, board):
    """Reproduce the archived, sample-specific screen in cents and shares."""
    name, ref, o, h, l, c, volume, amount, _ = q
    if (risk(name) or min(ref, l, volume, amount) <= 0 or
            not l <= min(o, c) <= max(o, c) <= h or
            not (100*l - 1)*volume <= 100*amount <= (100*h + 1)*volume):
        return "invalid_quote"
    k = 20 if board in {"CHINEXT", "STAR"} else 10
    if h > ((100+k)*ref+50)//100 or l < ((100-k)*ref+50)//100:
        return "outside_archived_band"
    if [x[0] for x in bars] != GRID:
        return "time_grid"
    if [o, h, l, c] != [bars[0][1], max(b[2] for b in bars),
                       min(b[3] for b in bars), bars[-1][4]]:
        return "daily_price"
    for _, op, high, low, cl, v, a in bars:
        e = max(500, (a + 999999)//1000000)
        if not (0 < low <= min(op, cl) <= max(op, cl) <= high and v > 0 and a > 0
                and low*v-e <= a <= high*v+e):
            return "bar_price_volume"
    if (100*abs(sum(b[5] for b in bars)-volume) > volume or
            100*abs(sum(b[6] for b in bars)-amount) > amount):
        return "daily_volume_amount"
    return "passed"


def data(source):
    raw = source.read_bytes()
    check(hashlib.sha256(raw).hexdigest() == DIGEST, "different source archive")
    blob = json.loads(gzip.decompress(raw).decode("utf8"))
    plan, tape = blob["design"], blob["tape"]
    groups = defaultdict(dict)
    counts = Counter()
    keys = set()
    check(len(plan["windows"]) == 16 and len(tape) == 320, "window count")
    days = [d for w in plan["windows"].values() for d in w]
    check(len(set(days)) == len(days) == 80, "dates")
    for rec in plan["records"]:
        code, signal = rec["c"], rec["d"]
        key = f"{signal}_{code}"
        check(key not in keys and rec["matched"] and not risk(rec["signal_name"]), "identity")
        keys.add(key)
        digest, observed = tape[key]
        check(digest and len(observed) == 5, "missing five-minute archive entry")
        for day in plan["windows"][str(signal)]:
            bars = observed[str(day)]
            reason = issue(rec["rows"][str(day)], bars, rec["board"])
            counts[reason] += 1
            if reason == "passed" and day in rec["ex"]:
                counts["ex_on_passed"] += 1
            elif reason == "passed":
                check(code not in groups[day], "duplicate asset-date")
                groups[day][code] = tuple(b[4] for b in bars)
    check(keys == set(tape) and counts["passed"] == 838 and counts["ex_on_passed"] == 4,
          "archive screen differs from the prior evidence")
    check(sum(map(len, groups.values())) == 834, "accepted asset-date count")
    days_used = {d: tuple(zip(*groups[d].values())) for d in sorted(days) if len(groups[d]) >= 2}
    return days_used, dict(counts)
