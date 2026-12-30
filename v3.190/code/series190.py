"""Compare the first H terms against unnormalized inclusion-exclusion."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from math import gcd
from collections import Counter
from flint import fmpz_poly as P
from itertools import product
def prod_terms(seq):
    a=P([1])
    for j in seq:a*=1-t**j
    return a

def divide(f,seq,n):
    a=[int(f[j]) for j in range(n)]
    for k in seq:
        for j in range(k,n):a[j]+=a[j-k]
    return a
t=P([0,1])
q=0
counts=Counter()
for H,M in product(range(3,28),range(4,26)):
    if gcd(H,M)!=1:continue
    for i in range(1,M-1):
        D=M-i
        if H*(D-1)<=2*M:continue
        base=H+2*i+1
        n=base+H
        B=sum(t**k for k in range(i+1,M))
        T=1+B+t**M
        I=range(1,i+1)
        J=range(1,M+1)
        # S_M - S_M/J - P_M + C, using [1], Theorem 3.
        A=divide(1-prod_terms(range(H+1,H+M)),J,n)
        F=divide((1+t**M)*prod_terms(range(H+1,H+i+1))
               +B*prod_terms(range(H,H+i))-T,I,n)
        actual=[a+b for a,b in zip(A,F)]
        U=sum(t**k for k in range(1,M))
        x=divide(t**H*U,J,n)
        y=divide(t**H*(B*(T-1+t**i)-T*U),I,n)
        assert actual==[a+b for a,b in zip(x,y)]
        assert actual[:base]==[0]*base
        assert actual[base:base+3]==[1,2+(D>=3),4+(i>=2)+2*(D>=3)+(D>=4)]
        q+=H
        counts[D]+=1
print(sum(counts.values()),'triples,',q,'successive dimensions checked')

