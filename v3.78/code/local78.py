"""GST v3.78. Quadratic identities and local order tests (Linux or WSL).

The indeterminate T is a local parameter. The models prescribe the
Wronskian orders outside the pair. They do not construct global inputs.
"""
from itertools import combinations
import resource

soft, hard = resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS,
                   (min(n for n in (soft, hard, 27_500_000_000) if n >= 0), hard))
if not __debug__:
    raise RuntimeError("Run without -O")

from sympy import ZZ, expand, ring, symbols

S, T = ring("T", ZZ)
labels = (1, 2, 3, 4, 5)
pairs = tuple(combinations(labels, 2))


def symbolic():
    # R = D q has symmetric matrix [[r,s],[s,t]].
    a, b, c, d, p, q, r, s, t = symbols("a b c d p q r s t")
    vi, vj = (a, b), (c, d)
    Q = a*d-b*c
    wi, wj = p*a+q*b, p*c+q*d
    U = (q, -p)
    for u, v, w in zip(U, vi, vj):
        assert expand(wj*v-wi*w-Q*u) == 0

    def polar(v, w):
        return r*v[0]*w[0]+s*(v[0]*w[1]+v[1]*w[0])+t*v[1]*w[1]

    H, lam = s**2-r*t, polar(U, U)
    ri, rj, m = polar(vi, vi), polar(vj, vj), polar(vi, vj)
    zi, zj = polar(vi, U), polar(vj, U)
    assert expand(m**2-ri*rj-H*Q**2) == 0
    assert expand(lam*Q**2-(wj**2*ri-2*wi*wj*m+wi**2*rj)) == 0
    assert expand(zi*Q-(wj*ri-wi*m)) == 0
    assert expand(zj*Q-(wj*m-wi*rj)) == 0
    assert expand(lam*ri-zi**2+H*wi**2) == 0
    assert expand(lam*rj-zj**2+H*wj**2) == 0
    assert expand(zi*wj-zj*wi-lam*Q) == 0

    # Homogeneous degrees for the case sum(d_e on T) = 4A - 4.
    A, i, j = symbols("A i j")
    D, Q = 2*A+4, 2*A+i+j
    wi, wj, zi, zj = A+i-2, A+j-2, A+i+2, A+j+2
    assert D+2*i+2*wj == D+i+j+wi+wj == D+2*j+2*wi == 2*Q
    assert D+2*i == 2*zi == 8+2*wi
    assert zi+wj == zj+wi == Q


def order(f):
    return min((mon[0] for mon in f), default=float("inf"))


def product(edge, r, u, reverse):
    """R(X,Y) = F X Y, w(X,Y) = G X. Here L=F and L'=1."""
    q = r-u
    assert 0 <= u <= 4 and q >= 1
    D, F = T**r, T**u
    Dp = D.exquo(F)
    assert Dp == T**q and D.gcd(F) == F

    # The order-q term is shared within a class if u>0. Differences
    # between two labels in that class still have exact order r.
    t = {i: S.one+i*F for i in labels}
    vanishes = {i: (i in edge) != reverse for i in labels}
    x = {i: Dp*t[i] if vanishes[i] else S.one for i in labels}
    yp = {i: S.one if vanishes[i] else Dp*t[i] for i in labels}
    y = {i: F*yp[i] for i in labels}
    outside = [i for i in labels if i not in edge]
    for i in labels:
        assert order(x[i]) == (q if vanishes[i] else 0)
        assert order(yp[i]) == (0 if vanishes[i] else q)
        assert x[i]*y[i] == D*t[i] and x[i]*yp[i] == Dp*t[i]
    g = r-1-(q if reverse else 0)
    if g < 0:
        # Even x alone vanishes too much on the outside triple.
        assert reverse and u == 0 and all(order(x[i]) > r-1 for i in outside)
        return False
    G = T**g
    w = {i: G*x[i] for i in labels}
    assert all(order(w[i]) == r-1 for i in outside)
    assert not reverse or (u >= 1 and g == u-1)
    for i, j in pairs:
        Q = x[i]*yp[j]-x[j]*yp[i]
        same = (i in edge) == (j in edge)
        assert order(Q) == (r if same else 0)
        assert x[i]*y[j]-x[j]*y[i] == F*Q
        twice_m = x[i]*y[j]+x[j]*y[i]
        assert twice_m == F*(x[i]*yp[j]+x[j]*yp[i])
        assert twice_m**2-4*D**2*t[i]*t[j] == F**2*Q**2
        assert D*t[i]*w[j]**2-twice_m*w[i]*w[j]+D*t[j]*w[i]**2 == 0
    return True


def nonzero(edge, sign):
    """R(X,Y) = X^2 - H Y^2, w(X,Y) = Y, U=(1,0), Lambda=1."""
    D, H = T, 1+3*T+T**8
    w = {i: 1+i*T for i in labels}
    z = {i: (sign if i in edge else -sign)*w[i]+i*i*T for i in labels}
    t = {i: (z[i]**2-H*w[i]**2).exquo(D) for i in labels}
    for i in labels:
        assert order(z[i]) == order(w[i]) == order(H) == 0
        assert D*t[i] == z[i]**2-H*w[i]**2
    for i, j in pairs:
        Q = z[i]*w[j]-z[j]*w[i]
        m = z[i]*z[j]-H*w[i]*w[j]
        same = (i in edge) == (j in edge)
        assert order(Q) == int(same)
        assert order(m) == int(same)
        assert order(z[i]*w[j]+z[j]*w[i]) == int(not same)
        assert m**2-D**2*t[i]*t[j] == H*Q**2
        assert D*t[i]*w[j]**2-2*m*w[i]*w[j]+D*t[j]*w[i]**2 == Q**2
        assert w[j]*D*t[i]-w[i]*m == Q*z[i]
        assert w[j]*m-w[i]*D*t[j] == Q*z[j]


if __name__ == "__main__":
    symbolic()
    normal = reversed_ok = blocked = simple = 0
    for edge in pairs:
        for r in range(1, 7):
            for u in range(min(4, r-1)+1):
                assert product(edge, r, u, False)
                normal += 1
                ok = product(edge, r, u, True)
                assert ok == (u >= 1)
                reversed_ok += int(ok)
                blocked += int(not ok)
        for sign in (-1, 1):
            nonzero(edge, sign)
            simple += 1
    assert (normal, reversed_ok, blocked, simple) == (200, 140, 60, 20)
    print("Symbolic polar, contraction, determinant and degree identities verified.")
    print("Ten pairs, 1 <= r <= 6, 0 <= u <= min(4,r-1), retained order r-u.")
    print(f"Lambda=0: {normal} normal models, {reversed_ok} reversed models.")
    print(f"Reversals excluded at u=0: {blocked}.")
    print(f"Lambda=1: {simple} simple-root models with opposite signs.")
    print(f"Pair checks in accepted models: {10*(normal+reversed_ok+simple)}.")
    print("Assigned local orders only. No global input is asserted.")
