"""Check that the two language wrappers select the same mathematics.

Run from anywhere with unoptimized Python 3.10+. Checks source correspondence,
not the truth of the mathematics or the semantic equivalence of translations.
"""
from collections import Counter
from pathlib import Path
import re

if not __debug__:
    raise RuntimeError("Run without -O")

HERE = Path(__file__).resolve().parent
SOURCE = (HERE / 'spectrum.tex').read_text(encoding='utf-8')


def group(s, pos):
    while s[pos].isspace():
        pos += 1
    assert s[pos] == '{', pos
    start, depth = pos + 1, 1
    pos += 1
    while depth:
        if s[pos] == '\\':
            pos += 2
            continue
        depth += (s[pos] == '{') - (s[pos] == '}')
        pos += 1
    return s[start:pos-1], pos


def refs(s):
    return re.findall(r'\\((?:eq)?ref|cite)(?:\[[^\]]*\])?\{([^}]+)\}', s)


def inline(s):
    assert s.count('$') % 2 == 0, s
    return Counter(re.findall(r'\$([^$]+)\$', s))


def check_source():
    for language, switch in (('en', 'false'), ('zh', 'true')):
        wrapper = (HERE / f'spectrum-{language}.tex').read_text(encoding='utf-8')
        assert wrapper.split() == [r'\newif\ifzh\zh' + switch, r'\input{spectrum.tex}']
    assert r'\ifzh' not in SOURCE.split(r'\begin{document}', 1)[1]
    twins = list(re.finditer(r'\\twin(?=\s*\{)', SOURCE))
    nmath, abstract_words, keywords = 0, 0, []
    for match in twins:
        line = SOURCE.count('\n', 0, match.start()) + 1
        en, pos = group(SOURCE, match.end())
        zh, pos = group(SOURCE, pos)
        assert not re.search(r'[\u3400-\u9fff]', en), ('Chinese in English', line)
        assert refs(en) == refs(zh), ('cross-references', line)
        assert inline(en) == inline(zh), ('inline mathematics', line)
        nmath += sum(inline(en).values())
        if en.startswith('Suppose a single losing'):
            abstract_words = len(en.split())
            assert not refs(en)
        if en.startswith('Borda count,'):
            keywords = en.split(',')
            assert len(keywords) == len(zh.split('，'))
    assert 0 < abstract_words <= 250 and 1 <= len(keywords) <= 7
    references = refs(SOURCE)
    labels = re.findall(r'\\label\{([^}]+)\}', SOURCE)
    citations = re.findall(r'\\bibitem\{([^}]+)\}', SOURCE)
    assert len(labels) == len(set(labels))
    assert len(citations) == len(set(citations))
    assert {key for kind, key in references if kind != 'cite'} <= set(labels)
    assert {key for kind, key in references if kind == 'cite'} == set(citations)
    body, appendices = SOURCE.split(r'\appendix')
    facts = r'\\begin\{(thm|prop|lem|cor)\}'
    main = re.findall(facts, body)
    assert main[:2] == ['thm', 'thm'] and main[9] == 'lem' and len(main) == 13
    assert re.findall(facts, appendices) == ['thm', 'thm']
    assert SOURCE.count(r'\begin{table}') == 4
    for filename in re.findall(r'\\includegraphics\[[^\]]+\]\{([^}]+)\}', SOURCE):
        assert (HERE / filename).read_bytes().startswith(b'%PDF-')
    print(len(twins), 'bilingual pairs,', nmath, 'paired inline formulas,',
          len(labels), 'unique labels,', len(citations), 'cited sources.')
    print('English abstract:', abstract_words, 'words,', len(keywords), 'keywords.')


if __name__ == '__main__':
    check_source()
