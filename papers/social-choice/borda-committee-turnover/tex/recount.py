"""Recount the four profiles extracted from each compiled PDF. Requires pypdf."""
from collections import Counter
from pathlib import Path
from pypdf import PdfReader
import re
import sys

base = Path(__file__).resolve().parents[1]
sys.path.insert(0,str(base/'code'))
from frontier import construct_exact

examples = [
    (7,6,17,5,(43,42,40,39)),
    (10,9,21,5,(51,50,48,47)),
    (10,9,22,6,(66,65,62,61)),
]


def check_pdf(path):
    doc = PdfReader(str(path))
    ballots = []
    small = []
    table = []
    for page in doc.pages:
        text = page.extract_text()
        assert '??' not in text
        for line in text.splitlines():
            words = line.split()
            compact = re.sub(r'c\s+([12])', r'c\1', line).split()
            if len(compact)==5 and set(compact)=={'a','b','D','c1','c2'}:
                small.append(compact)
            if compact and compact[0] in ('S', 'S′') and len(compact)==6:
                table.append(compact[1:])
            if len(words)>=17 and all(re.fullmatch(r'[abf][0-9]|D',w) for w in words):
                ballots.append([s.upper() for s in words])
    assert len(small)==4 and len(table)==2
    labels = small.pop()
    for post,expected in enumerate((['c2','c1','a'], ['c2','c1','b'])):
        scores = Counter()
        for row in small:
            names = [v for v in row if v!='D' or not post]
            scores.update({name:i for i,name in enumerate(reversed(names))})
        assert len(set(scores.values()))==5-post
        assert sorted(scores,key=scores.get,reverse=True)[:3] == expected
        assert [int(s) for s in table[post][:5-post]] == [scores[x] for x in labels[:5-post]]
    print(path.name, '3 seats, 1 replacement, 3 ballots, both score rows verified')
    assert len(ballots)==sum(d for k,h,n,d,cut in examples)
    for k,h,n,d,expected in examples:
        rows,ballots = ballots[:d],ballots[d:]
        assert rows==construct_exact(k,h,n,d)
        cutoffs = []
        for post,group in enumerate('AB'):
            totals = Counter()
            for row in rows:
                names = [x for x in row if not post or x!='D']
                assert len(set(names))==len(names)==n-post
                for i,x in enumerate(names):
                    totals[x] += len(names)-i-1
            assert max(Counter(totals.values()).values())<=h
            order = totals.most_common()
            assert {x for x,v in order[:k]}=={group+str(i) for i in range(k)}
            cutoffs.extend([order[k-1][1],order[k][1]])
        assert tuple(cutoffs)==expected
        print(path.name, (k,h,n,d), 'cutoffs', cutoffs)


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Run without -O')
    folder = Path(sys.argv[1]) if len(sys.argv)>1 else base
    for lang in ('en','zh'):
        check_pdf(folder/('spectrum-'+lang+'.pdf'))
