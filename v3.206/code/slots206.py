"""Ordered four-slot recursion. Compare the symbolic certificates after specialization."""
from fractions import Fraction as Q
from math import comb, factorial, prod
from pathlib import Path
import sys,json
from itertools import permutations
sys.path.insert(0,str(Path(__file__).resolve().parent))
from quartic206 import partitions,decode
def inc(t,j,d):
    return tuple(sorted((*t[:j],t[j]+d,*t[j+1:])))
def solve(maxp,m,c):
    previous={(0,0,0,0):Q(1)}
    for p in range(1,maxp+1):
        u=m-p
        M=m+p
        q={tuple(i+1 for i in t):x for t,x in previous.items()}
        x0=-p*prod(Q((1 if j==0 else -j)*(M-j))*(-c-j)*(M-c-j)/((p-j)*(m-j)*(p-c-j)*(m-c-j)) for j in range(p))
        for t in partitions(4*p):
            if t[0] or not t[1]:continue
            y=(1,)+t[1:]
            q[t]=-sum(((u+i)*q[inc(y,j,-1)] for j,i in enumerate(y) if i>1),start=Q(0))/(y.count(1)*(u+1))
        q[0,0,0,4*p]=x0
        for i in range(2*p):
            y=(0,0,i,4*p-1-i)
            J=0 if i==0 else 2
            q[inc(y,J,1)]=-sum((M-v)*q[inc(y,j,1)] for j,v in enumerate(y) if v!=i)/(y.count(i)*(M-i))
        for y in partitions(4*p-1):
            assert sum((M-v)*q[inc(y,j,1)] for j,v in enumerate(y))==0
        for y in partitions(4*p+1):
            if y[0]:assert sum((u+v)*q[inc(y,j,-1)] for j,v in enumerate(y))==0
        for t in q:
            if t[-1]<=2*p:assert q[t]==q[tuple(2*p-i for i in reversed(t))]
        for j in range(p):
            w=c+j
            C=[Q(1)]
            for k in range(4*p):C.append(C[-1]*(w-k)/(k+1))
            assert sum(v*len(set(permutations(t)))*prod(C[i] for i in t) for t,v in q.items())==0
        if 2<=p<=5:
            d=decode(p,data[str(p)])
            fac=prod((c-j)*(m+1-c-j)*(m+1-j) for j in range(1,p+1))
            for k,v in q.items():
                assert v*len(set(permutations(k)))*fac==sum(Q(int(a.p),int(a.q))*M**int(i)*c**int(j) for (i,j),a in d[k].to_dict().items())
        previous=q
    print('PASS',maxp,m,c)
data=json.loads(Path(__file__).with_name('quartic206.json').read_text())
for p in [2,3,4,5,7,10]:
    solve(p,p,Q(2*p,43))

for m in [7,13]:
    solve(6,m,Q(m+6,43))
