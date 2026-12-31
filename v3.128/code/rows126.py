"""The affine rows D,E,C from v3.120. Function from the v3.125 checker."""
import limit
import sympy as sp
from sympy.polys.rings import ring
from cubics122 import u, v, x, y, p, q, a, b, h, F, G, J, r, relation


def scale_rows():
    # v3.120 (6)-(10). Work with independent endpoint symbols.
    Z, t, r, u, v, x, y, p, q = ring("t r u v x y p q", sp.ZZ)
    K = t-1
    a, b = r*u*p, 1-r*v*q
    A, B = t-a, t-b
    I = t*K + r*((1-t)*x+t*q)
    L = t*K + r*((1-t)*p+t*y)
    W, V = r*u**2*x-t, K+r*v**2*y
    columns = [(-(1-t)*r*u*x, (1-t)*b), (t*(a-1), t*r*v*y), (t*K, t*K)]
    D, E = [], []
    for N, O in columns:
        rho = (L*O*W+2*A*B*K*N) % I
        eta = (I*N*V-2*A*B*t*O) % L
        R = rho.compose(t, Z.zero).exquo(r*r*x)
        S = eta.compose(t, Z.one).exquo(r*r*y)
        D.append(q*R-rho.compose(t, Z.one).exquo(r*r))
        E.append(p*S-eta.compose(t, Z.zero).exquo(r*r))
    C = [2*(r*u*x+b), -2*(r*v*y+1-a), r*((1+u**2)*x-q)-2*b]
    assert all(f.degree(r) <= 1 and f.degree(t) <= 0 for row in (D,E,C) for f in row)
    return sp.Matrix([[f.as_expr() for f in row] for row in (D,E,C)])


