"""Compare bilingual TeX sources and the numerical cells of the historical tables."""
from collections import Counter
from pathlib import Path
import json
import re

if not __debug__:
    raise RuntimeError("请保留断言")
HERE = Path(__file__).resolve().parent
PAPERS = HERE.parent
INLINE = re.compile(r"\$[^$]+?\$")
DISPLAY = re.compile(r"\\\[.*?\\\]|\\begin\{equation\}.*?\\end\{equation\}", re.S)
TARGET = re.compile(r"\\(?:ref|eqref|label|cite|bibitem|href)\{[^}]+\}")
TAB = re.compile(r"\\begin\{tabular\}.*?\n(.*?)\\end\{tabular\}", re.S)


def blocks(x):
    return x[x.index(r"\begin{document}"):].splitlines()


def table_nums(body):
    return [[list(map(int,re.findall(r"\b\d+\b",line.split("&",2)[-1])))
             for line in tab.splitlines() if line.count("&")>=6 and 'multicolumn' not in line
             and re.search(r'&\s*\d+\s*&',line)] for tab in TAB.findall(body)]


def check_tables(body):
    report = json.loads((HERE/'comparison.json').read_text('utf8'))
    first, second = table_nums(body)
    data, groups = [], []
    for day in report.values():
        a,b,c,d,e,f = day["rows"]
        data.append([a,c,d,e,f,b])
        groups.append(day['pairwise'][0]+day['pairwise'][1])
    assert first == data + [list(map(sum,zip(*data)))]
    assert second == groups
    assert list(map(sum,zip(*(x["shortest"] for x in report.values())))) == [285,275,282,294]
    assert list(map(sum,zip(*(x["changed"] for x in report.values())))) == [29,69]
    assert [sum(row[j]+row[j+2] for row in groups) for j in (0,3)] == [17,57]


def check_decomposition(body):
    # Keep formatting (e.g. thin spaces) out of numerical comparisons.
    line = next(t for t in body.splitlines() if r"28\,050" in t).replace(r"\,", "")
    values = [int(x) for x in re.findall(r"\d+", line)]
    assert values == [28050,2218,17465,789,801,7867,500,789,779]
    assert values[0] == sum(values[i] for i in (1,2,5,6))
    changes = next(t for t in body.splitlines() if "$+2,+2,-2,-2$" in t)
    assert re.findall(r"[+-]?\d+", changes)[:5] == ["+2","+2","-2","-2","22"]
    assert values[4]-values[8] == 22 and values[3] == values[7]
    stats = next(t for t in body.splitlines() if '2703' in t)
    assert [int(x) for x in re.findall(r"\d+",stats)] == [2703,2586,2657,843]


def check(key):
    zh, en = [(PAPERS / f"drawdown-{key}-{lang}.tex").read_text("utf8")
              for lang in ("zh","en")]
    assert not re.search(r"[\u4e00-\u9fff]",en)
    assert DISPLAY.findall(zh)==DISPLAY.findall(en)
    assert len(blocks(zh))==len(blocks(en))
    for i,(a,b) in enumerate(zip(blocks(zh),blocks(en)),1):
        assert Counter(INLINE.findall(a))==Counter(INLINE.findall(b)), ("inline math",i,a,b)
        assert Counter(TARGET.findall(a))==Counter(TARGET.findall(b)), ("targets",i,a,b)
        if "&" in a and "&" in b:
            assert re.findall(r"\d+",a)==re.findall(r"\d+",b), ("table",i)
    for t in (zh,en):
        labels=re.findall(r"\\label\{(.*?)\}",t)
        ref=re.findall(r"\\(?:eq)?ref\{(.*?)\}",t)
        cites={c for group in re.findall(r"\\cite\{(.*?)\}",t) for c in group.split(",")}
        bib=re.findall(r"\\bibitem\{(.*?)\}",t)
        assert len(labels)==len(set(labels)) and set(ref)<=set(labels)
        assert len(bib)==len(set(bib)) and cites==set(bib)
        assert "Carbon" in t and "OpenAI Codex" in t
        if key=="a":
            assert r"$n=4$ & $11$ & $10$" in t
            assert r"$n=5$ & $13$ & $[12,13]$" in t
            assert r"$n\ge6$ & $2n+3$ & $2n+3$" in t
            assert r"\label{thm:exactfour}" in t and r"\label{thm:exactn}" in t
            assert "12486" in t and "27760" in t
            assert r"G_{10}=\frac{20}{T+122}<\frac{20}{T+121}=F_{10}" in t
            assert r"w=(11476,10930,12460,1)" in t
            assert "322618" in t and "423801" in t
        if key=="b":
            check_tables(t)
            check_decomposition(t)
    print(key.upper(), "display math",len(DISPLAY.findall(zh)),
         "inline math",len(INLINE.findall(zh)), "tables",len(TAB.findall(zh)),
         "labels",len(labels),"references",len(bib))


if __name__ == "__main__":
    for k in ("a","b"):
        check(k)
