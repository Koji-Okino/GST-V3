"""A rational check directly in the Laurent quotient and via the pairing."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from flint import fmpq as Q, fmpq_mat as Mat
from functools import cache
from math import comb,prod
from collections import defaultdict
from itertools import combinations

e,m,q=7,10,29
N=e*m
r=N-e-m-q
assert r==24
@cache
def part(d,j=2):
    if d==0:return [()]
    return [(k,)+v for k in range(j,min(d,e)+1) for v in part(d-k,k)]
def coeff(a,t):
    return prod((Q(a,e)-j)/(1+t[:j].count(k)) for j,k in enumerate(t))
def row(d,a,mult=()):
    v=[0]*len(basis)
    for t in part(d):
        v[basis[tuple(sorted(t+mult))]]=coeff(a,t)
    return v

basis={u:i for i,u in enumerate(part(q+6))}
A=[row(m+j,m,t) for j in range(1,e) for t in part(q+6-m-j)]
B=[row(q+j,q,t) for j in range(1,7) for t in part(6-j)]
ranks=[Mat(v).rank() for v in (A,A+B[:-1],A+B)]
print('Weight 35, ambient dimension',len(basis),'ranks',*ranks)
assert len(B)==7 and ranks[2]==ranks[0]+7
@cache
def G(t):
    if not t:return Q(1)
    h=t[0]-1
    b=t[1:]
    def value(*x):return G(tuple(sorted(b+tuple(j for j in x if j>1))))
    s=(N+r-h*(e+m))*value(h)
    for a in range(1,h):s+=N*value(a,h-a)
    for j,l in enumerate(b):s-=l*G(tuple(sorted(b[:j]+b[j+1:]+(l+h,))))
    return s/(r-sum(t)+1)

rows=[]
for tail in ((3,),(5,),(3,4),(7,),(3,3,3),(4,5),(3,6),(9,),(3,4,4),(5,6)):
    terms={():1}
    for j in tail+(2,)*((r-5-sum(tail))//2):
        f=defaultdict(int)
        for t,u in terms.items():
            for k in range(j+1):
                f[tuple(sorted(t+(k,))) if k>1 else t]+=u*(-1)**(j-k)*comb(j,k)
        terms=f
    rows.append([sum(x*G(tuple(sorted(t+v))) for t,x in terms.items())
                 for v in ((),(2,),(3,),(4,),(2,2),(5,),(2,3))])
d=Mat(rows[:7]).det()
assert d
print('Determinant of the first seven rows',d)

