"""Exact cross-checks of (69)–(72) and (77)."""
from pathlib import Path
from runpy import run_path

root = Path(__file__).resolve().parent
run_path(str(root / "limit.py"))
import sympy as sp

core = run_path(str(root / "eight180.py"), run_name="core")
mono, tests, variation = (core[k] for k in ("mono", "tests71", "variation"))
t, a, b, c, d, x, y, h, z, j = sp.symbols("t a b c d x y h z j")
P, R = t*t + a*t + 1, t*t + b*t + c
Q, S = h*t*t + x*t - c*d, h*t*t + y*t + d

# Pseudo-division by a quadratic takes n-1 steps. Its remainder,
# multiplied by h, must give precisely the two outputs of (69).
for A, B, n in ((S**2*R.subs(t,-t), Q, 6), (t*t*P, Q, 4),
                (Q**2*P.subs(t,-t), S, 6), (t*t*R, S, 4)):
    coeffs = sp.Poly(A, t).all_coeffs()
    assert len(coeffs) == n+1
    u, v = mono(coeffs[::-1], *sp.Poly(B, t).all_coeffs())
    assert sp.expand(h*sp.prem(A,B,t) - u - v*t) == 0

# Test the four expressions themselves as well as their vanishing when
# both congruences hold with the same scalar. No divisions by h or j.
u,v,p,q,r,s,i0,j0 = sp.symbols("u v p q r s i0 j0")
assert tests(u,v,p,q,r,s,i0,j0) == (u*q-v*p, r*j0-s*i0, 2*u*i0-r*p, 2*v*j0-s*q)
assert all(sp.expand(e)==0 for e in tests(h**4*u,h**4*v,2*j*u,2*j*v,
                                           h**4*r,h**4*s,j*r,j*s))
for m, n, X, D in ((a,1,x,-c*d),(b,c,y,d),(a,1,y,d),(b,c,x,-c*d),
                   (a,1,-y,d),(b,c,-x,-c*d)):
    res = sp.resultant(t*t+m*t+n,h*t*t+X*t+D,t)
    assert sp.expand(res-core["rs"](m,n,X,D,h)) == 0
assert sp.expand(sp.resultant(Q,S,t)-h**2*(d+c*d)**2+h*(y-x)*(x*d+y*c*d)) == 0
print("Four scaled remainders, four necessary equations and seven resultants verified.")

# Fixed integer corpus. Compare row replacement with Res_t(chi,U+zG)
# including 24 nonreduced algebras. All 48 inputs are specified here.
def matrix(chi, V):
    return [[int(sp.Poly(sp.rem(V*t**k,chi,t),t).nth(i)) for i in range(4)]
            for k in range(4)]

nonzero = 0
for k in range(1,25):
    A = t*t + k*t - k
    B = t*t - k*t - k - 1
    U = (k+1)*t**3 - (2*k+3)*t + 7
    G = (k-4)*t**2 + 2*t + k*k
    for repeated, chi in enumerate((A*B, A**2)):
        assert (sp.degree(sp.gcd(chi,sp.diff(chi,t)),t)>0)==bool(repeated)
        lhs = variation(matrix(chi,U), matrix(chi,G))
        rhs = sp.Poly(sp.resultant(chi,U+z*G,t),z).nth(1)
        assert lhs==rhs
        nonzero += int(lhs!=0)
assert nonzero>0
print("First variation and resultant agree for 48 quartics, 24 with repeated factors.")
print("Nonzero first variations:",nonzero)
