"""Supplementary rational ranks in the original, unspecialized variables."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from functools import cache
from math import gcd
from flint import fmpq, fmpq_mat

# Sorted tuples represent monomials in x_2,...,x_e.
@cache
def part(e,n,lo=2):
    if n==0:
        return [()]
    return [(k,)+v for k in range(lo,min(e,n)+1) for v in part(e,n-k,k)]

@cache
def power(e,q,n):
    # Coefficient of v^n in (1 + sum x_k v^k)^(q/e), by differentiation.
    if n==0:
        return {():fmpq(1)}
    p={}
    for j in range(2,min(n,e)+1):
        s=fmpq((e+q)*j-e*n,e*n)
        for v,c in power(e,q,n-j).items():
            w=tuple(sorted(v+(j,)))
            p[w]=p.get(w,0)+s*c
    return {w:c for w,c in p.items() if c}

def ranks(e,m,q,i):
    n=q+i
    mons=part(e,n)
    def shifted(row,mul):
        d={tuple(sorted(k+mul)):v for k,v in row.items()}
        return [d.get(k,0) for k in mons]
    rows=[shifted(power(e,m,m+j),w) for j in range(1,e) for w in part(e,n-m-j)]
    rows+=[shifted(power(e,q,q+j),w) for j in range(1,i) for w in part(e,i-j)]
    before=fmpq_mat(rows).rank() if rows else 0
    rows.append(shifted(power(e,q,n),()))
    return before,fmpq_mat(rows).rank()

tests=[(4,5,[7,11]),(4,6,[7,9,11]),(5,6,[7,8,9,13,14,19]),(5,7,[9,11,13,16,18,23]),
       (6,8,[9,10,11,13]),(6,9,[10,11,13]),(6,10,[11,14]),(8,12,[13,14,15]),
       (9,12,[13,15]),(10,15,[16]),(12,16,[20])]
# The first four classes only. A digit 1 means rank increased.
counts=[0,0,0]
for e,m,qs in tests:
    for q in qs:
        assert q>m and all((q-a*e)%m for a in range(q//e+1))
        rs=[ranks(e,m,q,i) for i in range(1,5)]
        s=''.join(str(y-x) for x,y in rs)
        f=e*m-e-m
        if e==4:
            assert s[-1]=='0'
            counts[0]+=1
        elif gcd(e,m)>1:
            assert s=='1111'
            counts[1]+=1
        else:
            assert s==('1000' if q==f else '1100' if f-q in (e,m)
                       else '1110' if f-q in (2*e,2*m) else '1111')
            counts[2]+=1
        print(e,m,q,s,*[str(x)+'/'+str(y) for x,y in rs])
print("Checks for e=4, noncoprime e>=5 and coprime e>=5:",*counts)

# A second enumeration for the finite comparison at the end of Section 3.
# Here q determines the outer loop, and all matrices use differentiated series.
mixed=[]
for q in range(1,28):
    for m in range(6,q):
        for e in range(5,m):
            if gcd(e,m)!=1 or e*m-e-m-q!=e+m:
                continue
            x,y=ranks(e,m,q,4)
            assert y==x+1
            mixed.append(f"Mixed difference: e={e} m={m} q={q} ranks={x}/{y}")
other=Path(__file__).resolve().parents[1]/'results'/'alternate182.log'
lines=other.read_text(encoding='utf8').splitlines()
assert len(mixed)==8 and sorted(mixed)==sorted(v for v in lines if v.startswith("Mixed difference: "))
