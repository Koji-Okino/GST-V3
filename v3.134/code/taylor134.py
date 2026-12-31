"""An exact second-order check over Z[s] using Python-FLINT.

Freeze s and put V=s*v.  At the point on the moving curve, take the
parameter value eps=-p/q, treating p and q as constants for local changes.
The five rows below are K, H, Q, h+eps*theta and P multiplied respectively
by s^2, s^4, s^2, s^2*q and s^2.  No Hessians or specified kernel vectors
are used.  Coefficients in the displacement variable r give all jets.
"""
from itertools import permutations
from math import prod
import limit
from flint import fmpz_mpoly_ctx

if not __debug__:
    raise RuntimeError('Assertions must be enabled.')
R = fmpz_mpoly_ctx.get(('s','r'))
s,r = R.gens()
p = (s+1)**2*(s*s+1)
q = s*s*(s+1)**2+1
assert p.resultant(q,'s') == 5
base = (s+1,s+1,s**0,s**2,s**0)   # u,V,t,z,w

def rows(u,V,t,z,w):
    a = 1+t+u*(u-2*t)
    b = s**2*(1+w)+V*(V-2*s*w)
    A = (u-1)*t*((u+1)*t-2*u)-1
    B = (V-s)*w*((V+s)*w-2*V)-s**2
    D = s**2*u**2-V**2*z
    d = 2-t+z*(2-w)
    C = s**2*(u**2+t+w)+V**2-s*(s*u+V)*t*w
    M = s**2*u**2*t*(2-t*w)+V**2
    N = V**2*w*(2-t*w)+s**2*u**2
    X = s**2*u**2*A+z*M
    K = s**2*a-z*b
    H = s**2*(X+N)+V**2*z*B
    Q = a*(s**2*A+B)+d*A*B
    h = s**2*A+z**2*B+2*z*C
    theta = s**2+(V*w*z)**2
    P = a*D+d*X
    if (u,V,t,z,w) == base:
        assert not D and not X and not (s**2*A*N-z*B*M)
        assert d == 1+s**2 and h == s**2*p and theta == s**2*q
    return K,H,Q,q*h-p*theta,P

def jet(direction, order):
    entries = rows(*(x+r*y for x,y in zip(base,direction)))
    return [R.from_dict({(i,0):c for (i,j),c in row.terms() if j==order})
            for row in entries]

def det(columns):
    n = len(columns)
    return sum((-1)**sum(p[j]>p[k] for j in range(n) for k in range(j+1,n))
               *prod(col[i] for col,i in zip(columns,p)) for p in permutations(range(n)))

assert not any(rows(*base))
J = [jet([int(i==j) for i in range(5)],1) for j in range(5)]
assert not det(J)
A = [col[:4] for col in J]
kernel = [(-1)**i*det(A[:i]+A[i+1:]) for i in range(5)]
pivot = kernel[4]
assert pivot and not any(jet(kernel,1))
D2 = jet(kernel,2)
# First four equations fix a quadratic correction in the first four
# variables.  By the Schur complement, its residual in the last equation
# equals the following augmented determinant divided by the pivot.
aug = det(J[:4]+[D2])
assert aug
g = s**4+3*s**3+s**2-1
assert pivot == -4*s**8*(s+1)**3*(s**2+1)**2*g
assert aug == 2*s**2*(s-1)*(s+1)**3*pivot**3
print('Five cleared rows vanish. Full Jacobian determinant zero.')
print('Regular four-column pivot of degree',int(pivot.degrees()[0]))
print('Augmented determinant of degree',int(aug.degrees()[0]))
print('Quadratic coefficient for w-1 in the cleared P row is 2*s^2*(s-1)*(s+1)^3.')
print('Four auxiliary points of length two, total 8.')
