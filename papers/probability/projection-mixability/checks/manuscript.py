"""Check the manuscript's shared mathematics and cross-references without TeX.

This is a source-level consistency check for this particular paper. It does
not prove mathematical claims or certify the meaning of a translation.
"""
from pathlib import Path
import re
from collections import Counter

ROOT = Path(__file__).resolve().parent.parent


def group(s, pos):
    if s[pos] != "{":
        raise ValueError(s[pos:pos + 40])
    depth, i = 1, pos + 1
    while depth and i < len(s):
        if s[i] == "\\":
            i += 2
            continue
        depth += (s[i] == "{") - (s[i] == "}")
        i += 1
    if depth:
        raise ValueError("Missing closing brace")
    return s[pos + 1:i - 1], i


def textboxes(s):
    pos = 0
    while True:
        start = s.find(r"\pair{", pos)
        if start < 0:
            return
        en, i = group(s, start + 5)
        i += len(re.match(r"[%\s]*", s[i:])[0])
        zh, pos = group(s, i)
        yield s.count("\n", 0, start) + 1, en, zh


def math(s):
    return [x.strip() for x in re.findall(r"(?<!\\)\$(.*?)(?<!\\)\$", s, re.S)]


def refs(s):
    return re.findall(r"\\(?:eqref|ref|cite)(?:\[[^]]+\])?\{([^}]+)\}", s)


def audit(root):
    def read(name):
        return (ROOT / name).read_text(encoding="utf8")
    s = read(root)
    names = [root] + [f for f in re.findall(r"\\input\{(.+?\.tex)\}", s) if f != "preamble.tex"]
    total = inline = displays = 0
    problems = []
    joined = ""
    for name in names:
        data = read(name)
        joined += "\n" + data
        for line, a, b in textboxes(data):
            total += 1
            x, y = math(a), math(b)
            inline += len(x)
            if Counter(x) != Counter(y):
                problems.append((name,line,"formula",Counter(x)-Counter(y),Counter(y)-Counter(x)))
            if refs(a) != refs(b):
                problems.append((name,line,"reference",refs(a),refs(b)))
            if any(k in a+b for k in (r"\[",r"\begin{equation}",r"\begin{align}")):
                problems.append((name,line,"unexpected private display"))
        displays += data.count(r"\begin{equation}") + data.count(r"\[")
    lab = re.findall(r"\\(?:label|bibitem)\{([^}]+)\}", joined)
    dup = [k for k,v in Counter(lab).items() if v != 1]
    keys = {k for group_ in refs(joined) for k in group_.split(",")}
    missing = sorted(keys - set(lab))
    if dup or missing:
        problems.append(("references",dup,missing))
    print(root, "paired spans",total,"inline math pairs",inline,"shared displays",displays,
          "labels and bibliography keys", len(lab))
    return problems


def check_printed_values():
    """Read the shared TeX rows. Fail if the type-set and computed values drift."""
    from fractions import Fraction as F
    from from_appendix import ACTIVE, audit as solve
    from certified_constants import radial, asymptotic
    import json

    def require(test,msg):
        if not test:
            raise ArithmeticError(("TeX table consistency",msg))

    def rows(s):
        return [tuple(t.strip() for t in line.split(r"\\")[0].split("&"))
                for line in s.splitlines() if re.match(r"^\d+ &",line)]

    ex = (ROOT/"06-examples.tex").read_text(encoding="utf8")
    ap = (ROOT/"08-certificates.tex").read_text(encoding="utf8")
    rb = (ROOT/"S-B-radial.tex").read_text(encoding="utf8")
    require([r[1:] for r in rows(ap)]==ACTIVE,"active columns and rows")
    require([r[0] for r in rows(ap)]==list("12345"),"active row labels")
    sol = {(n,i):solve(n,i) for n in (5,6) for i in range(n+1)}
    require(" & $1/5$ & $1/5$" in ex and all(sol[n,0][0]==F(1,5) for n in (5,6)),
            "common full value")
    lines = rows(ex)
    require([r[0] for r in lines]==list("123456"),"deletions")
    for i,row in enumerate(lines,1):
        for n in (5,6):
            if i<=n:
                token=row[n-4]
                require(re.fullmatch(r"0\.\d{8}",token) is not None and
                        abs(sol[n,i][0]-F(token))<F(1,2*10**8), (n,i,token))
    def texratio(a):
        return r"\frac{"+str(a.numerator)+"}{"+str(a.denominator)+"}"
    for i in range(3):
        require(texratio(min(m[i] for v,m in sol.values())) in ap, ("minor",i+1))
    cert=json.loads((ROOT/"checks"/"relative_example.json").read_text(encoding="utf8"))
    for key in ("threshold","largest_deletion_value"):
        frac=F(cert[key])
        require(texratio(frac) in ex or str(frac) in ex,key)
    lo,hi=map(F,cert["varying"]["universal"]["dual_sum"])
    a,b=re.search(r"([.0-9]+)<\\rho_5<([.0-9]+)\s*\.",ex).groups()
    require(F(a)<lo/(1+lo)<=hi/(1+hi)<F(b),"rho_5")
    lines=rows(rb)
    require([int(r[0]) for r in lines]==[3,5,10,20],"dimensions in Table S1")
    for d,*row in lines:
        require(len(row)==4 and all(iv.rounds_to(v) for iv,v in zip(radial(int(d)),row)),
                ("radial",d))
    limit=asymptotic()
    a,b=re.search(r"(\d\.\d+)\\le 2\\Lambda\\le(\d\.\d+)",rb).groups()
    require(F(a)<=limit.lo<=limit.hi<=F(b),"enclosure for two Lambda")
    print("TeX tables agree with rational solutions and enclosures (Tables 2, 3 and S1).")


if __name__ == "__main__":
    check_printed_values()
    trouble = audit("main.tex") + audit("supplement.tex")
    for item in trouble:
        print(*item)
    if trouble:
        raise SystemExit("Source differences require attention.")
    print("Inline math multisets match within each paired span. Citation keys agree in order. Displays are shared.")
