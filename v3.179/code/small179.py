"""Supplemental exact ranks using the power recurrence and integer matrices."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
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

counts=[0,0,0]
for e in range(3,9):
    for m in range(e+1,17):
        if m%e==0:continue
        for q in range(1,24):
            if any((q-i*m)%e==0 for i in range(q//m+1)):
                continue
            cols=image(e,m,q+2)
            member=rank(cols)==rank(cols+[column(power(e,q,q+2))])
            assert member==(gcd(e,m)==1 and q==e*m-e-m)
            counts[0 if member else 1 if gcd(e,m)==1 else 2]+=1
print("Lemma 1, rational ranks, member / coprime nonmember / other nonmember",*counts)
checks=0
exceptions=[]
for e in range(3,13):
    for m in range(e+1,2*e+7):
        if m%e==0:continue
        cols=image(e,m,m+e+2)
        defect=len(cols)-rank(cols)
        assert defect==int((e,m)==(6,9))
        if defect:exceptions.append((e,m,e+2))
        checks+=1
print("Lemma 2, rational rank checks",checks,"exception",exceptions)
