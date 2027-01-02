"""Bivariate cancellation and checks on a finite grid."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).with_name("limit.py")))
from math import comb
import sympy as sp

z,t=sp.symbols("x y")
raw=(1-z)*(1-z**6*t)+z**2*(1-t)*(1-z**6*t)-(1-z)*(z**5+z**7)*t*(1-t)
goal=(1-z+z**2)*(1-z**2*t)*(1-z**3*t)
assert sp.expand(raw-goal)==0
print("Bivariate cancellation OK")
from flint import fmpz_poly as P
from functools import cache
x=P([0,1])
@cache
def G(n,r):
 if n*r==0:return x**0
 return G(n-1,r)+x**n*G(n,r-1)
def W(H,p):
 return (1-x)*(G(H,p)-x*G(H,p-1))+x**(p+1)*(G(H-1,p)-G(H-1,p-1))-(1-x)*x**(2*p+1)*G(H-2,p)
def D(H,p):
 return (x**(2*p+2)+x**(2*p+4))*sum(x**(4*j)*G(H-2,p-1-j) for j in range(p))

def labels(h,p):
    a=[x**0]+[P([]) for _ in range(p)]
    for i in (0,6,*range(4,h+1)):
        for k in range(1,p+1):
            a[k]+=x**i*a[k-1]
    return a[p]

def check(h,p):
    n=h-1
    d=D(h,p)
    w=W(h,p)
    assert w==(1-x)*(G(h,p)-x*G(h,p-1))+x**(2*p+2)*G(h-2,p)
    c=labels(h,p)
    assert w-(1-x)*x*d==(1-x+x**2)*c
    inner=G(n,p)-x*G(n,p-1)
    bound,rem=divmod(w-(1-x+x**2)*inner(x*x),x*(1-x))
    assert not rem and all(z>=0 for z in bound-d)
    beta=comb(h+p-2,p)
    gamma=comb(h+p-2,p-1)
    assert c(1)==inner(1)==beta and d(1)==2*gamma
    assert d.degree()==max(6*p,(p-1)*h+6)
    assert d[d.degree()]==(p if h==6 else 1)
    assert bound.degree()==2*p*n and bound[2*p*n]==1
    assert bound(1)==h*(h-3)*gamma//2 and (bound==d)==(h==4)
    return (p,h,beta,gamma,d.degree(),bound.degree(),d(1),bound(1))

print("p H beta gamma degreeD degreeU D(1) U(1)")
for h in range(4,21):
    for p in range(2,21):
        print(*check(h,p))
