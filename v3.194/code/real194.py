"""Exact symbolic identities for the exclusion of real degenerate pencils."""
from pathlib import Path
from runpy import run_path
from math import prod

run_path(str(Path(__file__).resolve().with_name("limit.py")))
from flint import fmpz_mpoly_ctx

ring = fmpz_mpoly_ctx.get(("p", "q", "t", "delta", "x", "y"))
p, q, t, delta, x, y = ring.gens()
u, v, w, r = 1+p, 1-p, 1+q, 1-q
cross = (u*u-w*w)*(v*v-r*r)+(u*u-r*r)*(v*v-w*w)
assert cross == 2*((p*p-q*q)**2-4*(p*p+q*q))
a, b = 2*delta*(delta+1), 2*delta*(delta-1)
D = delta**2
assert a-b == 4*delta and a+b == 4*D
A = (t-1-a)**2-4*a
B = (t-1-b)**2-4*b
J = t*t+(2-4*D)*t+4*D*D-3
E = t*t+(6-a-b)*t+(1-a)*(1-b)
O = 4*t+4-2*a-2*b
assert J == E-O == (t-2*D)**2+2*t-3
assert J*A.derivative("t")-A*J.derivative("t") == 4*(delta+1)*B
assert (2-4*D)**2-4*(4*D*D-3) == 16*(1-D)
print("Harmonic relation, quartics, derivative identity and discriminant verified.")

def weighted(roots, sign):
    """Return sums of z H(sign*z) and H(sign*z) after clearing denominators."""
    d = [1-sign*z for z in roots]
    weights = [(1+sign*z)*prod(d[:i]+d[i+1:]) for i,z in enumerate(roots)]
    return sum(z*c for z,c in zip(roots,weights)), sum(weights), prod(d)

for sign in (1, -1):
    f, g, h = weighted([sign*u, sign*v], sign)
    assert f == -6*sign*h and g == -2*h

X, Y = x*x-1, y*y-1
cases = [([], 24, 1),
         ([x], 4*(x*x-9), X),
         ([x,-x], -16*(x*x-3), X*X),
         ([x,y], -4*(x*y+3)*((x+y)**2-4), X*Y),
         ([x,y,-y], -4*(y*y-5)*(x*x*y*y+x*x+y*y-3), X*Y*Y)]
for roots, numerator, denominator in cases:
    f,g,h = weighted(roots,1)
    i,j,k = weighted(roots,-1)
    det = (6*h+f)*(2*k+j)-(2*h+g)*(-6*k+i)
    assert det*denominator == numerator*h*k
print("Both derivative rows and all five determinants verified.")
assert 4*D**2-3 + (4*D-2)-3 == 4*(D+2)*(D-1)
assert (3-2*D)**2-(4*D**2-3) == 12*(1-D)
print("Two reductions using the sum and product of the roots verified.")
