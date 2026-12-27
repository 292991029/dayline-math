"""上限口径的六、七、八股反例。命令行可选 6、7、8，默认八股。"""
from fractions import Fraction as F
from itertools import product
from random import Random
from math import gcd
import sys

if not __debug__:
    raise RuntimeError("核验需要开启断言")
n = int(sys.argv[1]) if len(sys.argv)>1 else 8
assert n in (6,7,8)
s, Q, N = n-2, 100, 100
S = range(s)
dot = lambda x,y: sum(a*b for a,b in zip(x,y))
neg = lambda x: tuple(-j for j in x)
if n==8:
    one=(1,)*s
    balanced = [x for x in product((1,-1), repeat=s) if sum(x)==0 and x[0]==1]
    sign, a = balanced[:2]
    v = [q if q[i]==sign[i] else neg(q) for i,q in enumerate(balanced[2:2+s])]
    last=neg(sign)
    normal=lambda t:t
else:
    sign=(1,)*(s-2)+(-1,-1)
    if n==6:
        one=(1,1,1,2)
        v=[(1,-1,-1,1),(-1,1,-1,1),(-1,0,-1,2),(0,1,1,-2)]
        last=(-1,-1,1,1)
        a=(-1,-1,0,2)
    else:
        one=(1,)*s
        v=[(1,-1,-1,0,1),(-1,1,-1,0,1),(-1,-1,1,0,1),
           (-1,0,1,-1,1),(-1,0,1,1,-1)]
        last=(0,-1,-1,1,1)
        a=(-1,-1,0,1,1)
    normal=lambda t:tuple(2*t[i]//one[i] for i in S)
u=normal(a)
r=dot(u,a)
D, W = 20*r, 4*r
J=sum(one)
assert dot(u,one)==0
G = [[Q*sign[i]*(i==j)+normal(v[i])[j] for j in S] for i in S]
G.append([-sum(r) for r in zip(*G)])
def coord(t):
    assert sum(t)%J == 0
    return t[:-1]+(sum(t)//J,)
def row(a):
    return [int(x) for x in (*[a[j]-a[-1] for j in range(s-1)],J*a[-1])]

def det(M):
    a = [r[:] for r in M]
    prev, sigma = 1, 1
    for i in S:
        if not a[i][i]:
            j = next((j for j in range(i+1,s) if a[j][i]), None)
            if j is None:
                return 0
            a[i], a[j] = a[j], a[i]
            sigma *= -1
        for j in range(i+1,s):
            for k in range(i+1,s):
                a[j][k] = (a[j][k]*a[i][i]-a[j][i]*a[i][k])//prev
        prev = a[i][i]
    return sigma*prev

def bez(a,b):
    if b == 0:
        return (1 if a>=0 else -1),0
    x,y=bez(b,a%b)
    return y, x-a//b*y

rng = Random(703)
for attempt in range(100):
    M = [[N*p+rng.randint(-1,1) for p in row(g)] for g in G]
    minors = [det(M[:i]+M[i+1:]) for i in range(s+1)]
    if gcd(*minors)==1:
        break
else:
    raise RuntimeError("未找到整格")
alpha, g = [],0
for d in minors:
    x,y=bez(g,d)
    alpha = [q*x for q in alpha]+[y]
    g = g*x+d*y
assert g==1
kernel = [(-1)**i*d for i,d in enumerate(minors)]
if kernel[0]<0:
    kernel = list(neg(kernel))
assert min(kernel)>0 and all(dot(c,kernel)==0 for c in zip(*M))
target = row(u)
target[-1] += D
def lift(rhs):
    out=[0]*(s+1)
    for i,c in enumerate(alpha):
        for j in range(s+1):
            if i==j or not c:
                continue
            mat=[rhs if p==j else r for p,r in enumerate(M) if p!=i]
            out[j]+=c*det(mat)
    assert [dot(col,out) for col in zip(*M)]==rhs
    return out
left=[lift([int(i==j) for j in S]) for i in S]
e=lift(target)
ts = [t for t in product(*(range(-b,b+1) for b in one)) if sum(t)%J==0]
assert [t for t in ts if dot(u,t)>=r]==[a]
f=lambda t:tuple(dot(coord(t),r) for r in M)
h=[max(col) for col in zip(*(f(t) for t in ts))]
for i,y in enumerate(v+[last]):
    assert [t for t in ts if f(t)[i]==h[i]]==[y]
    assert [t for t in ts if f(t)[i]==-h[i]]==[neg(y)]
    if i<s:
        assert 3*(N*Q*one[i]-2*N*J-J)>2*h[i]
R=10000+sum(abs(a)*b for a,b in zip(e,h))
w=[R*j+k for j,k in zip(kernel,e)]
P=50*(max(h)+1)
T=P*(sum(w)+1)
d=F(2*r,T+D+2*r+1)
O,C=T+W,T+D+2
lam,mu=(1-d)*O,F(C)/(1-d)
assert min(w)>1000 and T>100000 and T+2*r<lam<T+2*r+1
assert T+D+2*r+2<mu<T+D+2*r+3
assert F(2*r-1,T) < d < F(2*r+1,T+D+2*r+2)
# 带内的每行均在 M 的实列空间，整数左逆保证参数是整数。
def quote(t,x):
    return f(t)+(x,)
zero=(0,)*s
o,c=quote(zero,W),quote(one,2)
A=lambda p:T+dot(p,w+[1])
def values(p):
    a=A(p)
    return (a,)+tuple(a-(x-y)*z for x,y,z in zip(p,o,w+[1]))
rows=[quote(t,x) for t in ts for x in range(W+1) if lam<=A(quote(t,x))<=mu]
def owners(p):
    tags={('ext',i,1 if x>0 else -1) for i,x in enumerate(p[:-1]) if abs(x)==h[i]}
    if not p[-1]:
        tags.add('low')
    return tags
modes={p:owners(p) for p in rows}
den=d.denominator
num=den-d.numerator
vs=[(x,A(x)*den,values(x)[-1]*den) for x in rows]
for x in rows:
    ax,bx=A(x)*num,values(x)[-1]*num
    for y,ay,by in vs:
        if ax>ay:
            continue
        if ax==ay:
            modes[x].add(('peak',0))
            modes[y].add(('trough',0))
        if bx>=by:
            modes[x].add(('peak',-1))
            modes[y].add(('trough',-1))
assert all(len(z)<=1 for z in modes.values()) and not modes[o] and not modes[c]
tasks=set().union(*modes.values())
assert len(tasks)==2*(s+2)+3
for tag in sorted(tasks,key=str):
    print(tag,sum(tag in z for z in modes.values()))
mid=lambda t:quote(t,3*r-dot(u,t))
arms=[mid(q) for p in v+[last] for q in (neg(p),p)]
small=[mid(a),mid(neg(a))]
anchor=[quote(one,2*r+1),quote(one,1)]
def check(xs,ys):
    path=[o]+arms+xs+[quote(one,0)]+ys+[c]
    assert all(p in rows for p in path)
    for col,H in zip(zip(*path),h):
        assert min(col)==-H and max(col)==H
    assert min(p[-1] for p in path)==0 and max(p[-1] for p in path)==W
    out=[]
    for col in zip(*(values(p) for p in path)):
        out.append(max(F(max(col[:j+1])-y,max(col[:j+1])) for j,y in enumerate(col)))
    assert out[0]<=d and min(out[1:-1])>=d
    assert (out[0]==d)==bool(ys) and (out[-1]>=d)==bool(xs)
    return len(path)-2
assert check(small,[])==2*n+1 and check([],anchor)==2*n+1 and check(small,anchor)==2*n+3
print("尝试序号",attempt,"报价数",len(rows),"互斥任务",len(tasks))
print("M",M,"h",h,"w",w,"P",P,"d",d,sep="\n")
