"""Symbolic top-weight determinant, with the exponent ratio left indeterminate."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).with_name('limit.py')))
from sympy import symbols, prod, factorial, binomial, Matrix, Poly, QQ
from math import gcd
c,p=symbols('c p')
# Set s=1. In each weight, distinct powers of p still distinguish monomials.
def B(n):
    return sum(prod(c-j for j in range(n-i))*p**i/factorial(n-2*i)/factorial(i)
               for i in range(1+n//2))
def X(n):
    return sum(B(j)*binomial(a-j,n-j)*(-c/a)**(n-j) for j in range(n+1))
for a in range(5,9):
    R=QQ.poly_ring(c)
    powers=[Poly(B(j),p,domain=R) for j in (a+1,a+2)]
    rows=[v*Poly(p**i,p,domain=R) for j,v in zip((a+1,a+2),powers)
          for i in range((2*a-j)//2+1)]
    rows.append(Poly(B(3),p,domain=R)*Poly(X(3),p,domain=R)*Poly(X(2),p,domain=R)**(a-3))
    assert len(rows)==a+1 and max(v.degree() for v in rows)<=a
    mat=Matrix([[v.nth(i) for i in range(a+1)] for v in rows])
    det=Poly(mat.det(method='domain-ge'),c,domain=QQ)
    assert det
    roots=sorted(det.ground_roots())
    forbidden=[int(a/z) for z in roots if z and (a/z).is_Integer and a/z>a and gcd(int(a/z),a)==1]
    assert not forbidden
    print('a',a,'degree',det.degree(),'rational roots',*roots,'admissible b',forbidden)
