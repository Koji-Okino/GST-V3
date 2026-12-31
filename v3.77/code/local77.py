"""GST v3.77. Product quadratics, local orders and common-factor removal.

The local columns model the two classes at a root. The tuple w is assigned
the outside orders in (9), not obtained from global Wronskians here.
"""
from itertools import combinations
import resource

soft, hard = resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS,
                   (min(n for n in (soft, hard, 27_500_000_000) if n >= 0), hard))
if not __debug__:
    raise RuntimeError("Run without -O")

from sympy import ZZ, expand, ring, symbols

R, z = ring("z", ZZ)
labels = (1, 2, 3, 4, 5)
edges = tuple(combinations(labels, 2))


def symbolic():
    # V_i=(a,b), V_j=(c,d). Write D*q=x*y as a product of linear forms.
    a, b, c, d, p, q, u, v, G = symbols("a b c d p q u v G")
    xi, xj = p*a+q*b, p*c+q*d
    yi, yj = u*a+v*b, u*c+v*d
    Q, L = a*d-b*c, p*v-q*u
    ti, tj, H = xi*yi, xj*yj, xi*yj+xj*yi  # D*t_i, D*t_j, 2D*E_ij
    wi, wj = G*xi, G*xj
    assert expand(xi*yj-xj*yi-L*Q) == 0
    assert expand(H**2 - 4*ti*tj - L**2*Q**2) == 0
    assert expand(ti*wj**2 - H*wi*wj + tj*wi**2) == 0
    assert expand(wj*a-wi*c-G*q*Q) == expand(wj*b-wi*d+G*p*Q) == 0

    # Degrees of (11)-(14), including deletion of F of degree f.
    A, i, j, h, ell, f = symbols("A i j h ell f")
    D, Q = 2*A+ell, 2*A+i+j
    xi, xj, yi, yj = i+h, j+h, i+D-h, j+D-h
    wi, wj = A+i-2, A+j-2
    assert 2*(D+i+j) == 2*D+2*i+2*j == 2*ell+2*Q
    assert xi+yi-f == D-f+2*i
    assert xi+yj-f == xj+yi-f == ell-f+Q == D-f+i+j
    assert D+2*i+2*wj-2*Q == D+i+j+wi+wj-2*Q == D+2*j+2*wi-2*Q == ell-4
    assert (ell-4).subs(ell, 0) == -4 and (ell-4).subs(ell, 2) == -2


def order(g):
    return min((mon[0] for mon in g), default=float("inf"))


def model(edge, r, F, L):
    # D=z^r F, L=F L'. Extra roots of F in deletion tests are simple.
    D = z**r*F
    Dp, Lp = D.exquo(F), L.exquo(F)
    assert D.gcd(L) == F and Dp.gcd(Lp) == R.one
    x = {i: i*D if i in edge else R.one for i in labels}
    v = {i: R.one if i in edge else i*D for i in labels}
    y = {i: L*v[i] for i in labels}
    yp = {i: y[i].exquo(F) for i in labels}
    G = z**(r-1)
    w = {i: G*x[i] for i in labels}
    t = {i: L*i for i in labels}
    for i in labels:
        assert x[i]*y[i] == D*t[i] and x[i]*yp[i] == Dp*t[i]
        assert order(x[i]) == (r if i in edge else 0)
        assert order(yp[i]) == (0 if i in edge else r)
    outside = [i for i in labels if i not in edge]
    assert all(order(w[i]) == r-1 for i in outside)
    # Reversing x and v preserves the product but even v alone has
    # order r outside. No polynomial multiplier can bring it down to r-1.
    assert all(order(v[i]) > r-1 for i in outside)
    for i, j in edges:
        Q = x[i]*v[j]-x[j]*v[i]
        same = (i in edge) == (j in edge)
        assert order(Q) == (r if same else 0)
        if F != R.one:
            assert D.gcd(Q) == (D if same else R.one)
        H = x[i]*y[j]+x[j]*y[i]
        assert not H.rem(F)
        assert H**2 == 4*D**2*t[i]*t[j]+L**2*Q**2
        assert not (D*t[i]*w[j]**2-H*w[i]*w[j]+D*t[j]*w[i]**2)
        assert x[i]*y[j]-x[j]*y[i] == L*Q
        assert x[i]*yp[j]-x[j]*yp[i] == Lp*Q
        assert x[i]*yp[j]+x[j]*yp[i] == H.exquo(F)


if __name__ == "__main__":
    symbolic()
    ordinary = deletion = 0
    for edge in edges:
        for r in range(1, 7):
            model(edge, r, R.one, R.one)
            ordinary += 1
        for F, L in ((z-1, (z-1)*(z+2)), (z**2-1, z**2-1)):
            assert (z*F).gcd((z*F).diff(z)) == R.one
            model(edge, 1, F, L)
            deletion += 1
    print("Symbolic product, determinant, contraction and degree identities verified.")
    print(f"Local models with L=1: {ordinary} (10 edges, multiplicities 1 through 6).")
    print(f"Squarefree deletion models: {deletion} (F of degree one or two).")
    print(f"Reversed assignments excluded by (9): {ordinary+deletion}.")
    print(f"Pair checks: {10*(ordinary+deletion)}. No global input is asserted.")
