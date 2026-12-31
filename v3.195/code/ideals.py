"""Small direct checks over Q of ideal membership from the defining series."""
from collections import Counter
from functools import cache
from math import gcd, factorial, prod
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from flint import fmpz_mat

@cache
def basis(e,w):
    if w==0:return [()]
    if w<2 or e<2:return []
    return basis(e-1,w)+[t+(e,) for t in basis(e,w-e)]

@cache
def series(e,u,j):
    # Multiply the entire coefficient by the nonzero integer e^w w!.
    w=u+j
    def value(t):
        d=prod(factorial(b) for b in Counter(t).values())
        return factorial(w)//d*e**(w-len(t))*prod(u-e*i for i in range(len(t)))
    return [(t,value(t)) for t in basis(e,w)]

def dependent(e,m,q,h):
    w=q+h
    pos={t:i for i,t in enumerate(basis(e,w))}
    rows=[]
    for u,stop in ((m,e-1),(q,h)):
        for j in range(1,stop+1):
            for b in basis(e,w-u-j):
                row=[0]*len(pos)
                for t,z in series(e,u,j):
                    row[pos[tuple(sorted(t+b))]]=z
                rows.append(row)
    return fmpz_mat(rows).rank()==fmpz_mat(rows[:-1]).rank()

for h in range(2,8):
    count=hits=0
    for e in range(h+1,h+4):
        for m in range(e+1,15):
            if gcd(e,m)!=1:continue
            for q in range(m+1,24-h):
                if any((q-v)%e==0 for v in range(0,q+1,m)):continue
                r=e*m-e-m-q
                i,j=next(((r-t)//e,t//m) for t in range(0,r+1,m) if (r-t)%e==0)
                result=dependent(e,m,q,h)
                assert result==((i+1)*(j+1)<h)
                count+=1
                hits+=result
    assert count>hits>0
    print('Index',h,'direct ideal tests',count,'dependent',hits,'independent',count-hits)
