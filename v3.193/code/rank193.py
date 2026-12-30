"""Rational certificates for 31 <= q <= 40 using selected weight coordinates.

Build all columns by taking divisors of each retained monomial.
Rows are indexed by a Laurent power u and the multiplier exponents.
Each scaled entry is also checked from the original binomial series.
"""
from pathlib import Path
from runpy import run_path
here=Path(__file__).resolve().parent
run_path(str(here/"limit.py"))
from itertools import product
from math import prod, factorial, comb
from fractions import Fraction as F
from flint import fmpz_mat

def partitions(n,lo,hi,L):
    if n==0:
        yield ()
    elif L and lo<=n<=hi*L:
        for t in range(lo,min(hi,n)+1):
            for v in partitions(n-t,t,hi,L-1):
                yield (t,)+v

def check(e,m,q,L,lo):
    N=q+6
    retained=list(partitions(N,lo,e,L))
    assert len(retained)==len(set(retained)) and retained
    rows={}
    coeff={}
    for u in (m,q):
        v=F(1)
        for j in range(L+1):
            coeff[u,j]=v
            v=v*(F(u,e)-j)/(j+1)
    for col,parts in enumerate(retained):
        indices=sorted(set(parts))
        alpha=tuple(parts.count(i) for i in indices)
        for gamma in product(*(range(a+1) for a in alpha)):
            wt=sum(i*c for i,c in zip(indices,gamma))
            d=len(parts)-sum(gamma)
            for u,end in ((m,e-1),(q,6)):
                if not 1<=N-wt-u<=end:
                    continue
                key=u,tuple((i,c) for i,c in zip(indices,gamma) if c)
                if key not in rows:
                    rows[key]=[0]*len(retained)
                value=e**(L-d)*prod(u-e*h for h in range(d))
                value*=prod(comb(a,c) for a,c in zip(alpha,gamma))
                # Check the scaling by expanding the original rational power.
                original=coeff[u,d]*factorial(d)/prod(factorial(a-c) for a,c in zip(alpha,gamma))
                assert value==original*e**L*prod(factorial(a) for a in alpha)/prod(factorial(c) for c in gamma)
                assert rows[key][col]==0
                rows[key][col]=value
    target=rows.pop((q,()))
    before=list(rows.values())
    rank=fmpz_mat(before).rank()
    assert fmpz_mat(before+[target]).rank()==rank+1
    return len(retained),len(before),rank

def read(file):
    lines=(here.parent/'data'/file).read_text(encoding='ascii').splitlines()
    return [tuple(map(int,t.split())) for t in lines[1:]]

cases=read("projection193.tsv")
for e,m,q,L,lo,w,h,b in cases:
    assert 31<=q<=40 and 2<=lo<=e and 1<=L<20
    assert check(e,m,q,L,lo)==(w,h,b)
print('Exact rational increments',len(cases))
print('Largest projected dimension',max(x[5] for x in cases),'largest prior row count',max(x[6] for x in cases))
