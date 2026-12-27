"""Verify the exact minimum for every positive integer gap, with no optimization or third-party packages.

Run python -I -B verify.py.  Names 1..6 are losers, A,B,C incumbents.
In the lower bound, Z is the average incumbent, never a new candidate.
A form is a 23-tuple (21 pair coefficients, mass coefficient, constant).
Each constraint says that its form is nonnegative.
"""
from fractions import Fraction
from itertools import combinations, permutations
from pathlib import Path
from collections import Counter
import json

ROOT = Path(__file__).resolve().parent
L = '123456'
C = L + 'Z'
NAMES = 'ABC' + L
EDGES = list(combinations(C, 2))


def require(test, message):
    if not test:
        raise ValueError(message)


def recount():
    rows = []
    for line in (ROOT/'profile44.txt').read_text(encoding='ascii').splitlines():
        mult, ballot = line.split()
        require(sorted(ballot) == sorted(NAMES) and int(mult)>0, line)
        rows.extend([ballot]*int(mult))
    require(len(rows)==44, 'electorate')
    sets = []
    for out in '-' + L:
        scores = dict.fromkeys(NAMES.replace(out, ''),0)
        for ballot in rows:
            for i,x in enumerate(reversed(ballot.replace(out, ''))):
                scores[x] += i
        ranks = sorted(scores, key=scores.get, reverse=True)
        require(scores[ranks[2]]>scores[ranks[3]], ('cutoff',out))
        win = ''.join(sorted(ranks[:3]))
        require(win=='ABC' if out=='-' else set(win).issubset(L),('winner',out))
        require(sum(scores.values()) == 44*len(ranks)*(len(ranks)-1)//2,'score sum')
        if out!='-':
            sets.append(win)
        print(out, ' '.join(str(scores.get(x,'---')) for x in NAMES), win,
              'gap', scores[ranks[2]]-scores[ranks[3]])
    return '-'.join(sets)


def unit(j):
    return tuple(int(i==j) for i in range(23))


def combine(*terms):
    return tuple(sum(k*row[i] for k,row in terms) for i in range(23))


D = unit(21)
ONE = unit(22)
F = {}
for i,(x,y) in enumerate(EDGES):
    F[x,y] = unit(i)
    F[y,x] = combine((1,D),(-1,unit(i)))


def basic_forms():
    initial = []
    for x,y in EDGES:
        initial.extend((F[x,y],F[y,x]))
    for x,y,z in combinations(C,3):
        cycle = combine((1,F[x,y]),(1,F[y,z]),(1,F[z,x]))
        initial.extend((combine((1,cycle),(-1,D)),combine((2,D),(-1,cycle))))
    return initial


def score(x,out):
    rivals = L.replace(out,'').replace(x,'')
    parts = [(1,F[x,y]) for y in rivals]
    parts.append((1,D) if x=='Z' else (3,F[x,'Z']))
    return combine(*parts)


def parse(tag):
    graph = tag.split('-')
    require(len(graph)==6,tag)
    for out,win in zip(L,graph):
        require(len(win)==3 and win==''.join(sorted(set(win))) and
                set(win)<=set(L)-{out},('invalid committee',tag))
    return graph


def system(tag):
    graph = parse(tag)
    forms = basic_forms()
    for out,win in zip('-'+L, ['Z']+graph):
        for x in win:
            for y in C:
                if y!=out and y not in win:
                    forms.append(combine((1,score(x,out)),(-1,score(y,out)),(-1,ONE)))
    require(len(forms)==172,len(forms))
    return forms


def total(forms,weights):
    require(len(weights)>0,'empty sum')
    terms=[]
    for i,w in weights:
        require(type(i) is int and 0<=i<len(forms) and type(w) is int and w>0,
                'weight/index')
        terms.append((w,forms[i]))
    result=combine(*terms)
    require(all(a==0 for a in result[:21]),'pair coefficient remains')
    return result[21:]


def verify_node(node,forms):
    if "c" in node:
        a,b = total(forms,node['c'])
        require(a==0 and b<0,'leaf must imply a negative constant is nonnegative')
        return 1
    j,k=node['j'],node['k']
    require(type(j) is int and 0<=j<=21 and type(k) is int,'split')
    # Pair counts are integral. For a comparison with Z multiply by 3 first.
    scale=3 if j<21 and 'Z' in EDGES[j] else 1
    left=combine((k,ONE),(-scale,unit(j)))
    right=combine((scale,unit(j)),(-k-1,ONE))
    return (verify_node(node["left"],forms+[left])+
            verify_node(node["right"],forms+[right]))


def exhaust(graphs):
    # Each of the 6 deletions admits 10 choices. Encode an ordered graph with
    # six decimal digits. All permutations are tested, without canonicalization.
    opts = {i:{''.join(xs):j for j,xs in enumerate(combinations(L.replace(i,''),3))}
            for i in L}
    nodes = tuple((i,win) for i in L for win in opts[i])
    number = {node:j for j,node in enumerate(nodes)}
    graphids = [[number[i,w] for i,w in zip(L,parse(tag))] for tag in graphs]
    data=bytearray(10**6)
    for perm in permutations(L):
        tr=dict(zip(L,perm))
        digit=[opts[tr[i]][''.join(sorted(tr[x] for x in win))] * 10**L.index(tr[i])
               for i,win in nodes]
        for a,b,c,d,e,f in graphids:
            data[digit[a]+digit[b]+digit[c]+digit[d]+digit[e]+digit[f]]=1
    require(data.count(1)==10**6,'missing graph')
    # An independent orbit count by Burnside. Each cycle of deleted names has
    # one free winner set, fixed by the appropriate power of this permutation.
    fixed_sum=0
    for perm in permutations(L):
        tr=dict(zip(L,perm))
        rem=set(L)
        fixes=1
        while rem:
            start=min(rem)
            x=start
            cycle=[]
            while x in rem:
                rem.remove(x)
                cycle.append(x)
                x=tr[x]
            cnt=0
            for win in opts[start]:
                ws=set(win)
                for _ in cycle:
                    ws={tr[y] for y in ws}
                cnt+=ws==set(win)
            fixes*=cnt
        fixed_sum+=fixes
    require(fixed_sum==720*len(graphs),'orbit count')
    print('Coverage',data.count(1),'maps,',len(graphs),'orbits, Burnside sum',fixed_sum)


def audit_profile(profile, r, expected):
    d=sum(profile.values())
    require(all(sorted(v)==sorted(NAMES) and type(n) is int and n>0
                for v,n in profile.items()), 'invalid complete ranking')
    require(d==(44 if r==1 else 2*((187*r+8)//9)),'voter count')
    gaps=[]
    for out,winners in zip('-'+L,['ABC']+parse(expected)):
        scores={x:0 for x in NAMES if x!=out}
        for v,n in profile.items():
            v=v.replace(out,'')
            for j,x in enumerate(v):
                scores[x]+=n*(len(v)-1-j)
        gap=min(scores[x] for x in winners)-max(scores[x] for x in scores if x not in winners)
        require(gap>=r,('gap',r,out,gap))
        gaps.append(gap)
    return d,gaps


def audit_seeds(tag):
    import sys
    sys.path.insert(0,str(ROOT))
    from construct import BASES, construct, seed
    for r in [1,2,3,5,6,9]:
        d,gaps=audit_profile(seed(r),r,tag)
        print('Seed',r,'voters',d,'cutoffs',*gaps)
    require(set(BASES)==set(range(2,11)),'residues')
    for r in range(2,11):
        require(sum(BASES[r])==r and set(BASES[r])<={2,3,5,6,9},'composition')
        require(sum(2*((187*s+8)//9) for s in BASES[r])==2*((187*r+8)//9),'base sum')
        require(2*((187*(r+9)+8)//9)-2*((187*r+8)//9)==374,'period')
    for r in list(range(1,100))+[10**8+5,10**21]:
        audit_profile(construct(r),r,tag)


def pair_bound(tag,weights,reverse):
    forms=system(tag)
    require(len(weights)>0,'empty sum')
    terms=[]
    for i,w in weights:
        require(type(i) is int and 0<=i<len(forms) and type(w) is int and w>0,'dual')
        terms.append((w,forms[i]))
    z=combine(*terms)
    n=z[21] if reverse else z[0]
    expected=F['2','1'] if reverse else F['1','2']
    require(n>0 and z[:22]==combine((n,expected))[:22],'pair direction')
    require(-9*z[22]==187*n,'pair ratio')
    print('Integral pair bound',tag,'21' if reverse else '12',n,-z[22])


def main():
    witness=recount()
    duals={}
    for line in (ROOT/'duals.txt').read_text(encoding='ascii').splitlines():
        tag,*entries=line.split()
        require(tag not in duals,'duplicate')
        duals[tag]=[list(map(int,e.split(':'))) for e in entries]
    exhaust(duals)
    exceptional=set()
    infinite=0
    others=[]
    for tag,weights in duals.items():
        a,b=total(system(tag),weights)
        require(a>=0 and b<0,'positive margin')
        if a==0:
            infinite+=1
        elif -b<=43*a:
            exceptional.add(tag)
            require(Fraction(-b,a)==Fraction(374,9),'exception check')
        else:
            others.append(Fraction(-b,a))
    require(witness in exceptional and len(exceptional)==2,'exception list')
    print('Contradictions',infinite,'other lower bounds',len(others),'minimum',min(others))
    require(min(others)>44,'other graphs at every scale')
    p=json.loads((ROOT/'pair_bounds.json').read_text(encoding='ascii'))
    require(set(p)==exceptional,'exception pairs')
    for tag,(fwd,rev) in p.items():
        pair_bound(tag,fwd,False)
        pair_bound(tag,rev,True)
    trees=json.loads((ROOT/'branches.json').read_text(encoding='ascii'))
    for record in trees:
        tag=record['graph']
        require(tag in exceptional and record['mode']==0 and record['bound']==43,'root')
        forms=system(tag)+[combine((43,ONE),(-1,D))]
        count=verify_node(record['proof'],forms)
        exceptional.remove(tag)
        print(tag,'integral cases verified',count)
    require(not exceptional,'uncovered case')
    audit_seeds(witness)
    print('Exact minimum for 3 of 9 with strict cutoffs. 44 at r=1, 2*ceil(187*r/9) for r>=2.')


if __name__=='__main__':
    main()
