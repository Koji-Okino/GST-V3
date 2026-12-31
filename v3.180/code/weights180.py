"""The exact finite end of the kernel classification at j=e+3."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from collections import Counter
from functools import cache
from math import prod, factorial, gcd
from itertools import combinations_with_replacement
import sympy as S

@cache
def mon(e,n):
    if n==0:return ((),)
    if e<2 or n<2:return ()
    return mon(e-1,n)+tuple(p+(e,) for p in mon(e,n-e))

k=S.Symbol('k')
def full(e,m):
    # Compare rows t*x_e^k for m+ke, removing the common factor
    # (theta+k)_k * t_e!/(t_e+k)! (falling product).
    th=S.Rational(m,e)
    cols=[p for i in range(1,e) for p in mon(e,e+3-i)]
    def entry(t,p):
        h=Counter(t)
        for i in p:
            if i!=e:h[i]-=1
        if min(h.values())<0:return 0
        coeff=prod(th-i for i in range(len(t)-len(p)))/prod(factorial(v) for v in h.values())
        return coeff*(h[e]+k if e in p else 1)
    return S.Matrix([[entry(t,p) for p in cols] for t in mon(e,m+e+3)])

def high(e,m,a):
    N=m+e+3
    h=range(a,e+1)
    pairs=[(i,j) for i,j in combinations_with_replacement(h,2) if i+j<=e+2]
    rows=[]
    assert 3*a>e+2
    for r in range((N+e-1)//e,N//a+1):
        for t in combinations_with_replacement(h,r):
            if sum(t)!=N:continue
            rows.append([(m+e*(2-r))*t.count(i) for i in h]+
                        [e*t.count(i)*(t.count(j)-(i==j)) for i,j in pairs])
    return S.Matrix(rows)

for e,m,d in [(4,6,2),(4,10,1),(6,9,1),(8,12,1)]:
    A=full(e,m).subs(k,0)
    rank=A.to_DM().rank()
    assert A.cols-rank==d
    print('exception',e,m,'columns',A.cols,'rank',rank)

for e,m in [(4,14),(6,8),(6,10),(6,15)]:
    A=full(e,m)
    rows=A.subs(k,0).T.rref()[1]
    assert len(rows)==A.cols
    det=A[list(rows),:].det(method='domain-ge')
    factor=S.cancel(det/((e*k+m+e+1)*(e*k+m+e+3)))
    assert factor.is_Rational and factor!=0
    print('shift',e,m,'minor of order',A.cols,'verified')

special=[(8,10),(9,12),(10,14),(12,14),(14,16)]
for e,m in special:
    a=(2*e+5)//5 if m==e+2 else e//2+1
    A=high(e,m,a)
    assert A.to_DM().rank()==A.cols
    print('high',e,m,a,A.cols)
count=0
for e in range(8,18):
    a=e//2+1
    b=a+1
    for m in range(e+5,9*e):
        if m%e==0 or gcd(e,m)==1:continue
        N=m+e+3
        r=(N-b+e-1)//e+1
        if r>=9:continue
        full_interval=N>=e+(r-1)*b
        other=N<=(r-1)*e or N>=(r+1)*b
        overlap=(r==4 and 2*e-3*b+1>=2)
        if (full_interval and other) or (not full_interval and overlap):continue
        A=high(e,m,a)
        assert A.to_DM().rank()==A.cols
        print('high',e,m,a,A.cols)
        count+=1
assert count==14
