"""Characteristic zero direct check. Form each homogeneous quotient separately,
then stack the linear constraints reading off the negative coefficients."""
from runpy import run_path
from pathlib import Path
here=Path(__file__).resolve().parent
run_path(str(here/"limit.py"))
from math import gcd,factorial
from collections import Counter
from functools import cache
@cache
def part(e,n,mn=2):
    if not n: return ((),)
    return tuple((i,)+t for i in range(mn,min(e,n)+1) for t in part(e,n-i,i))
def cases():
    for e in range(3,11):
        for m in range(e+1,61):
            if gcd(e,m)!=1: continue
            for i in range(1+40//e):
                for j in range(1+(40-i*e)//m):
                    r=i*e+j*m
                    k=(1+i)*(1+j)
                    q=e*m-e-m-r
                    if k>=e and q>m:
                        yield e,m,q,r,k

from flint import fmpz_mat, fmpq
from math import prod,lcm
@cache
def coeff(e,u,W):
    def entry(t):
        return fmpq(prod(u-j*e for j in range(len(t))),e**len(t)*prod(factorial(c) for c in Counter(t).values()))
    return [(t,entry(t)) for t in part(e,W)]
def vectors(e,W,spec):
    pos={b:i for i,b in enumerate(part(e,W))}
    coords={}
    for row,(u,p) in enumerate(spec):
        for t,v in coeff(e,u,W-sum(p)):
            coords[row,pos[tuple(sorted(t+p))]]=v
    den=lcm(*(int(v.denominator) for v in coords.values()))
    mat=fmpz_mat(len(spec),len(pos))
    for (i,j),v in coords.items():
        mat[i,j]=int(v*den)
    return mat
@cache
def quotient(e,m,W):
    ideal=vectors(e,W,[(m,p) for j in range(1,e) for p in part(e,W-m-j)])
    rows,den,rank=ideal.rref()
    piv=[next(j for j in range(rows.ncols()) if rows[i,j]) for i in range(rank)]
    free=[j for j in range(rows.ncols()) if j not in piv]
    proj=fmpz_mat(rows.ncols(),len(free))
    for h,j in enumerate(free):
        proj[j,h]=den
        for i,b in enumerate(piv):proj[b,h]=-rows[i,j]
    assert (ideal*proj).is_zero() and proj.rank()+ideal.rank()==rows.ncols()
    return proj
def one(e,m,q,n):
    coeffs=[p for w in range(n+1) for p in part(e,w)]
    assert coeffs[0]==()
    stacked=[]
    d=n//(e-1)
    for t in range(1,d+2):
        W=q+n+t
        ev=vectors(e,W,[(q,p) for p in coeffs])
        stacked.extend((ev*quotient(e,m,W)).transpose().tolist())
        if t>=d:
            a=fmpz_mat(stacked).rank() if stacked else 0
            b=fmpz_mat(stacked+[[1]+[0]*(len(coeffs)-1)]).rank()
            assert b-a==(t==d),(e,m,q,n,t,a,b)
    return d
if __name__=='__main__':
    count=0
    data=[]
    for e,m,q,r,k in cases():
        if q>20:continue
        count+=1
        for n in range(e-1,k):
            data.append((e,m,q,r,k,n,one(e,m,q,n)))
    assert (count,len(data))==(63,162)
    assert data==[tuple(map(int,line.split()))[:7] for line in (here.parent/'data/depth.tsv').read_text().splitlines() if int(line.split()[2])<=20]
    print("Rational leading row tests at both depths, triples and degrees",count,len(data))
