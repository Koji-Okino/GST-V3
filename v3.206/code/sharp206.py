"""Expansion in centered power sums for five tests of exact fourth order."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).with_name("limit.py")))
from itertools import product
from fractions import Fraction as Q
from math import prod, factorial, gcd
from functools import cache
from sympy import symbols, Poly
# Use independent variables for each argument, expand before assigning moments.
def jets(n):
    X=symbols('x:'+str(n+2)); y,z=X[-2:]
    V=prod(X[i]-X[j] for j in range(n) for i in range(j))
    W=prod(X[i]-X[j] for j in range(n) for i in range(1,j))
    # D uses n variables, E uses n+2.
    def terms(f,args):
        poly=Poly(f,*args)
        d={}
        for mon,c in poly.terms():
            key=tuple(sorted(mon));d[key]=d.get(key,0)+int(c)
        return {k:v for k,v in d.items() if v}
    return terms(V**4,X[:n]),terms(V**2*W**2*prod((y-X[j])*(z-X[j]) for j in range(1,n)),X)
def eval_poly(C,mom):
    return sum(coef*prod(mom[k] for k in mon) for mon,coef in C.items())
def test(M,H,p):
    n=p+1
    U=tuple(range(1,p))+ (p+3,0)
    L=Q(M,H); s=M-p+1
    V4=prod(U[i]-U[j] for j in range(n) for i in range(j))**4
    d,e=get(n)
    for alpha in [L,1]:
        w=(1,)*(p-1)+(alpha,s-alpha)
        av=sum(Q(a*b,M) for a,b in zip(w,U))
        mom=[sum(a*(b-av)**k for a,b in zip(w,U)) for k in range(4*p+1)]
        assert mom[1]==0
        D=eval_poly(d,mom); E=eval_poly(e,mom)
        assert D==factorial(n)*prod(w)*V4
        assert n*E==sum(a*a for a in w)*D
        term=n*E-(p-1+L**2+(s-L)**2)*D
        if alpha==L: assert not term
        else:
            assert term==2*(L-1)*(s-1-L)*factorial(n)*(s-1)*V4!=0
    print(M,H,p,len(d),len(e),'PASS')
get=cache(jets)
for args in [(6,7,2),(5,11,2),(6,13,3),(7,13,3),(13,5,3)]:test(*args)
