"""Exact minors, exceptional relations and root-field identities for (1)-(25)."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from functools import cache
from fractions import Fraction
from math import gcd, prod, factorial
from collections import Counter
import sympy as s


@cache
def parts(e, n):
    # Exponents of the variables of weights 2,...,e in a monomial of weight n.
    if n < 0:
        return ()
    if n == 0:
        return ((0,) * (e-1),)
    if e == 2:
        return ((n//2,),) if n%2 == 0 else ()
    return tuple(p + (i,) for i in range(n//e+1)
                 for p in parts(e-1, n-i*e))


@cache
def coeff(e, q, p):
    # Coefficient of the monomial p in W^(q/e).
    if min(p) < 0:
        return 0
    return prod(Fraction(q,e)-j for j in range(sum(p))) / prod(factorial(a) for a in p)


# The finite end of the partition argument. Columns are x^w C_k(m).
x,y,z,w,v = s.symbols("x y z w v")
Arow=[-17*x**2*y/216-x*w/9+17*y*z/54,
      -17*x**3/216+5*x*z/54+17*y**2/36+v/9,
      11*x*y/18-2*w/9,-7*x**2/54+2*z/27,y]
print("e m rows columns rank")
for e,m,n,rank in [(4,6,4,4),(4,10,4,4),(6,8,12,12),(6,9,12,11),
                   (6,10,12,12),(9,15,39,39),(9,21,39,39)]:
    src=[(k,p) for k in range(1,e) for p in parts(e,e+2-k)]
    dst=parts(e,m+e+2)
    mat=s.Matrix([[coeff(e,m,tuple(i-j for i,j in zip(t,p))) for k,p in src] for t in dst])
    assert len(src)==n and mat.to_DM().rank()==rank
    print(e,m,len(dst),n,rank)
    if rank<n:
        vec=mat.nullspace()[0]
        gens=[sum(a*prod(h**j for h,j in zip((x,y,z,w,v),p))
                  for a,(l,p) in zip(vec,src) if k==l) for k in range(1,e)]
        assert gens==Arow

# Check the determinant from [1, (18)] alongside the new test.
r=s.symbols("r")
old=s.Matrix([[(2*r+1)/(r+1),r+s.Rational(1,6)],
              [1,(r+2)*(r+1)/(2*r+1)]])
assert s.cancel(old.det())==s.Rational(11,6)
print("Previous exceptional determinant at (4,6,5) equals 11/6.")
# The two specializations of the exceptional relation.
u,b,i,j,a = s.symbols("u b i j a")
row=[s.expand(t.subs({x:2*u,y:2*b,z:u**2,w:2*u*b,v:b**2})) for t in Arow]
assert row==[-4*u**2*b/9,-4*u**3/9+2*b**2,2*u*b,-4*u**2/9,2*b]
fall = lambda t,n:prod(t-k for k in range(n))
d=(2*i+3*j-8)/3
def ratio(r,t):
    correction={1:d+2-i-j,2:1,3:1/(d+3-i-j)}
    return fall(i,r)*fall(j,t)*correction[r+t]/((d+2)*(d+1))
value=sum(c*ratio(r,t) for B in row for (r,t),c in s.Poly(B,u,b).terms())
assert s.cancel(value-2*(3*d+8)/(3*d+6))==0
for l,var in ((5,w),(6,v)):
    S=2*a-8+l
    d=S/3
    base={x:2*u,y:0,z:u**2,w:0,v:0}
    correction=0
    for k,t in enumerate(Arow,1):
        for (r,),c in s.Poly(s.diff(t,var).subs(base),u).terms():
            if not c:continue
            assert 2*r+k+l==8
            correction+=c*fall(a,r)/prod(d-a+h+1 for h in range(r))
        for (r,),c in s.Poly(t.subs(base),u).terms():
            if not c:continue
            assert 2*r+k==8 and r in (2,3)
            correction+=c*d/2*fall(a,r)/(d*(d-1)*prod(d-a+h+1 for h in range(r-2)))
    assert s.cancel(correction-(S+8)/3)==-s.Rational(17,9)
print("Relation (18), multinomial ratio (20), both corrections -17/9 verified.")

# Direct check of the trace identity for symbolic e and m.
E,M=s.symbols('E M')
trace=(E-1)*M/E+(2*E-3+2*M-4*M/E)/2
div=3*(1-1/E)+E-s.Rational(3,2)
assert s.cancel(trace-div-(E*M-E-M-1)/E-(E-2)*(M-2)/E)==0
# Compute delta_3 in coefficient coordinates via (3) at q=e.
T=s.Symbol('T')
for e in range(3,16):
    X=[s.Integer(1),s.Integer(0)]+list(s.symbols('a2:'+str(e+1)))
    W=sum(x*T**(e-i) for i,x in enumerate(X))
    p2,p3=-2*X[2],-3*X[3]
    D=s.Poly(-(T**3-p3/e)*s.diff(W,T)+(e*T**2+p2)*W,T)
    assert D.degree() <= e-2
    assert s.expand(sum(s.diff(D.nth(e-i),X[i]) for i in range(2,e+1))
                    -div.subs(E,e)*p2)==0
print("Trace difference (E-2)(M-2)/E and 13 divergence checks verified.")
