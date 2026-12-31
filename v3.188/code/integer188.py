"""Binomial-power coefficients and integer elimination on homogeneous pieces."""
from collections import Counter
from math import gcd, factorial, prod
from functools import cache
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).with_name("limit.py")))
@cache
def chainparts(k,t=2):
 if k==0:return ((),)
 return tuple((x,)+a for x in range(t,min(k,e)+1) for a in chainparts(k-x,x))
@cache
def series(u,w):
 L=w//2
 scale=factorial(L)*e**L
 D={}
 for t in chainparts(w):
    numerator=scale*prod(u-i*e for i in range(len(t)))
    denom=e**len(t)*prod(factorial(x) for x in Counter(t).values())
    a,b=divmod(numerator,denom)
    assert b==0
    if a:D[t]=a
 return D
def test(m,q,index):
 w=q+index
 piv={}
 def check(u,d,t):
    z={tuple(sorted(r+t)):v for r,v in series(u,d).items()}
    while z:
        k=max(z)
        if k not in piv:
            c=gcd(*z.values())
            piv[k]={x:y//c for x,y in z.items()}
            return False
        g=piv[k]
        c=gcd(z[k],g[k]); a=z[k]//c;b=g[k]//c
        z={x:y*b for x,y in z.items()}
        for x,y in g.items():
            z[x]=z.get(x,0)-a*y
            if not z[x]:del z[x]
    return True
 for h in range(1,min(e,w-m+1)):
    for t in chainparts(w-m-h):
        check(m,m+h,t)
 for h in range(1,index):
    for t in chainparts(index-h):
        check(q,q+h,t)
 return check(q,w,())
out=Counter()
table=Path(__file__).resolve().parents[1]/'results'/'coeff188.tsv'
data={}
for line in table.read_text().splitlines()[1:]:
    E,M,Q,H,D,K,V=line.split()
    key=tuple(map(int,(E,M,Q,H)))
    assert key not in data
    data[key]=int(V)
for e in range(6,13):
 chainparts.cache_clear()
 series.cache_clear()
 for m in range(e+1,24):
    gaps=set(range(m+1,25))-{e*i+m*j for i in range(25//e+1) for j in range(25//m+1)}
    for q in sorted(gaps):
        for h in range(5,min(10,e-1,max(5,26-q))+1):
            val=test(m,q,h)
            assert val==data.pop((e,m,q,h)),(e,m,q,h)
            out[h,val]+=1
assert not data
for h in range(5,11):
    print(h,out[h,True],out[h,False])
print(sum(out.values()),'integer reductions matched')
