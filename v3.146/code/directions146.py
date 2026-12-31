"""Upper bound for length-two directions over fixed endpoints with K_0=0."""
from scale146 import (u, v, w, r, t, a, b, G, J, U, phi, psi, chi, ell,
                      get, exact, span, coeff, primitive_equal)


def fw(poly, i):
    return get(poly, 2, i)


T, S = [exact(coeff(G,0)*coeff(J,i)-coeff(G,i)*coeff(J,0),w**3) for i in (1,2)]
assert T.degrees()[:3] == (24,24,5)
assert S.degrees()[:3] == (26,26,6)
A = [fw(T,i) for i in range(6)]
for i in range(6):
    assert A[i] == -A[5-i].compose(v,u,w,r,t)
B = exact(A[0],coeff(a,0)**2)
C = exact(A[5],exact(coeff(b,0),w*w)**2)
O = 4*u**6-24*u**5+60*u**4-65*u**3-15*u**2+63*u+7
D = B.resultant(C,1).gcd(B.resultant(A[1],1))
primitive_equal(D,(u*u+1)*O*(2*u-1)**2*(u-3)**3*phi**4*(u-1)**6*u**7*psi**16)
print("Degree-five equation: endpoint gcd degree 66.")
O2 = O.compose(v,u,w,r,t)
for k in (u-1,u-3):
    primitive_equal(B.resultant(O2,1).gcd(k), 1)
assert ell == (u-1)*(u-3)+w*(v-1)*(v-3)

# First recover v from u, then specialize the two remaining equations.
V = 14+1039*u+383*u**2-944*u**3+512*u**4-124*u**5
assert span(O,O2,A,130*v-V,0) == 30


def substitute(poly):
    n = poly.degrees()[1]
    return sum(get(poly,1,k)*V**k*130**(n-k) for k in range(n+1))


# The dummy variable v is reduced modulo v, hence contributes no columns.
assert span(O,v,[substitute(S),substitute(U)],1+0*u,18) == 114
print("Exceptional endpoint ranks 30 and 114. At most five directions.")
