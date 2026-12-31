"""The equal-slope exception to the constant-h branch, over the rationals.
Requires the cubics122.py distributed with GST v3.124.
"""
import limit
import sympy as s
from cubics122 import u,v,x,p,y,q,r,a,b,c,d,h,ell

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

K=(1+u**2)*x+(1-2*u)*p
A=(u*u-1)*p*p+2*u*(1-u)*p*x-x*x
B=(v*v-1)*q*q+2*v*(1-v)*q*y-y*y
H=A+B+2*((u*u+v*v)*x*y-(u+v)*p*q+p*y+q*x)
tests=(a.coeff(r,0)-A,b.coeff(r,0)-B,h.coeff(r,1)-H,
       c-x*x*(1-r*v*v*y),d+b+y*y*(1-r*u*u*x),
       h.coeff(r,0)+K,ell-(K+p+q-2*x-2*y))
assert all(s.expand(t)==0 for t in tests)
print("Seven quotient coefficient identities checked over ZZ.")

z=s.Symbol("z")
Y=z*z
Q=2*(1+Y)-p
U=z*p-Q
V=1+p-Y-Q
special={x:1,y:Y,q:Q,u:z*v}
def at(expr):
    return s.expand(expr.xreplace(special))

assert at(K-(1+v*v)*y-(1-2*v)*q)==s.expand(V-2*v*U)
E=(Q+z**6*p)*(2*Y-p*Q)+2*z**6
assert at(s.expand(b+z**4*a).coeff(r,1))==s.expand(v*v*E)
def clear(expr):
    # (2U)^2 times the polynomial, replacing each 2Uv by V.
    # This operation never divides by U, even if U vanishes.
    f=s.Poly(at(expr),v)
    assert f.degree()<=2
    return s.expand(sum(f.nth(i)*V**i*(2*U)**(2-i) for i in range(3)))

F=clear(B+z**4*A)
G=clear(H)
resultants=[s.Poly(s.resultant(E,j,p),z,domain=s.QQ) for j in (F,G)]
common=resultants[0].gcd(resultants[1]).monic()
assert common==s.Poly(z**4*(z*z+1)**2,z,domain=s.QQ)
assert s.expand(s.rem(F,z*z+1,z)+16*p**3*z*(p-1))==0
print("Resultant degrees:", *(a.degree() for a in resultants))
print("Monic gcd:",s.factor(common.as_expr()))
print("F modulo z^2+1: -16*p^3*z*(p-1).")
