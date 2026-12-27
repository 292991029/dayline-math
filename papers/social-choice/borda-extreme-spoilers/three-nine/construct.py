"""Return compressed, complete rankings for three seats, nine names, gap r.
The keys of each Counter are strings from most to least preferred.
No data files outside this directory and no optimizers are needed.
"""
from pathlib import Path
from collections import Counter
import sys

ROOT = Path(__file__).resolve().parent
SEEDS = {1:44, 2:84, 3:126, 5:208, 6:250, 9:374}
# Use the representative in {2,...,10}, followed by copies of the 9-gap block.
BASES = {2:(2,),3:(3,),4:(2,2),5:(5,),6:(6,),7:(2,5),8:(3,5),9:(9,),10:(5,5)}


def optimum(r):
    if type(r) is not int or r<1:
        raise ValueError('r must be a positive integer')
    return 44 if r==1 else 2*((187*r+8)//9)


def seed(r):
    file = 'profile44.txt' if r==1 else f'base{r}.txt'
    rows=Counter()
    front=0 if r==1 else SEEDS[r]//2
    for line in (ROOT/file).read_text(encoding='ascii').splitlines():
        n,vote=line.split()
        n=int(n)
        if n<=0 or sorted(vote)!=sorted('123456ABC' if r==1 else '123456Z'):
            raise ValueError(line)
        if r==1:
            rows[vote]+=n
        else:
            use=min(n,front)
            if use:
                rows[vote.replace('Z','ABC')]+=use
            if n>use:
                rows[vote.replace('Z','CBA')]+=n-use
            front-=use
    if sum(rows.values())!=SEEDS[r] or front:
        raise ValueError(file)
    return rows


def construct(r):
    n=optimum(r)
    if r==1:
        return seed(1)
    q,rem=divmod(r-2,9)
    rows=Counter()
    for k in BASES[rem+2]:
        rows.update(seed(k))
    if q:
        rows.update({x:q*y for x,y in seed(9).items()})
    if sum(rows.values())!=n:
        raise ValueError('size')
    return rows


if __name__=='__main__':
    r=int(sys.argv[1]) if len(sys.argv)>1 else 1
    for order,count in sorted(construct(r).items()):
        print(count,order)
