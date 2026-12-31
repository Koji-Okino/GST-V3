"""Finite rational checks independent of the trace and interval eliminations."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from collections import Counter
from functools import cache
from fractions import Fraction
from math import gcd,lcm
from flint import fmpz_mat

@cache
def mon(e,w):
    if w==0:
        return ((),)
    if e<2 or w<2:
        return ()
    return mon(e-1,w)+tuple(p+(e,) for p in mon(e,w-e))

def times(P,Q):
    return tuple(sorted(P+Q))

@cache
def power(e,q,w):
    # Y=(1+sum x_j t^j)^(q/e), from e W Y'=q W' Y.
    if w==0:
        return {():Fraction(1)}
    a={}
    for j in range(2,min(e,w)+1):
        c=Fraction(q*j-e*(w-j),e*w)
        for p,v in power(e,q,w-j).items():
            r=times(p,(j,))
            a[r]=a.get(r,0)+c*v
    return {p:v for p,v in a.items() if v}

def column(poly,p=()):
    scale=lcm(*(x.denominator for x in poly.values()))
    return {times(m,p):int(x*scale) for m,x in poly.items()}

def image(e,m,w):
    return [column(power(e,m,m+i),p)
            for i in range(1,e) for p in mon(e,w-m-i)]

def rank(cols):
    if not cols:return 0
    rows=sorted(set().union(*cols))
    index={p:j for j,p in enumerate(rows)}
    mat=fmpz_mat(len(rows),len(cols))
    for i,col in enumerate(cols):
        for p,c in col.items():
            mat[index[p],i]=c
    return mat.rank()


checks=Counter()
for e in range(4,9):
    for m in range(e+1,17):
        if m%e==0:continue
        for q in range(m+1,25):
            if any((q-i*m)%e==0 for i in range(q//m+1)):continue
            w=q+3
            rows=image(e,m,w)
            # X = -2 x_2 / e
            xc={times(a,(2,)):-2*v/e for a,v in power(e,q,q+1).items()}
            p=power(e,q,q+3)
            r=e*m-e-m-q
            dep=gcd(e,m)==1 and r in (0,e,m)
            u=rows+[column(xc)]
            assert (rank(u+[column(p)])==rank(u))==dep
            if dep:
                lam=0 if r==0 else Fraction(1,m-1 if r==e else e-1)
                delta={a:p.get(a,0)-lam*xc.get(a,0) for a in set(p)|set(xc)}
                assert rank(rows)==rank(rows+[column(delta)])
                checks[{0:'f',e:'f-e',m:'f-m'}[r]]+=1
            else:
                checks['coprime' if gcd(e,m)==1 else 'noncoprime']+=1
print('Gaps above m:',sum(checks.values()),sorted(checks.items()))
count=0
for e in range(3,13):
    for m in range(e+1,2*e+7):
        if m%e==0:continue
        rows=image(e,m,m+e+3)
        assert len(rows)-rank(rows)=={(4,6):2,(4,10):1,(6,9):1,(8,12):1}.get((e,m),0)
        count+=1
print('Weight e+3:',count,'rational ranks checked directly.')
