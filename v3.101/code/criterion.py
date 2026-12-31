"""Verify the singleton determinant in the five coordinates of GST v3.97.

All coefficient arithmetic is over ZZ.  Here v denotes the second coordinate
v' of that paper, x denotes I(0), and d denotes twice n-o.  The polynomial
test concerns realizations.  Its zero set alone does not certify realization.
"""
import limit
from sympy import ZZ
from sympy.polys.rings import ring


def split_identities():
    # A, B here are the two singleton polynomials.  C = (AIO-BLN)/F.
    _, A, B, G, K, H, I, J, L, N, O, W, Z, t, d = ring(
        "A B G K H I J L N O W Z t d", ZZ)
    # JC=LOW+ABKN implies C(JL+AFK)=O(L^2W+A^2IK).
    assert L*(L*O*W + A*B*K*N) + A*K*(A*I*O - B*L*N) == O*(L**2*W + A**2*I*K)
    # At the singleton roots HLOW-IJNZ vanishes by the two Delta identities.
    P, Q = H*K*O, G*J*N
    X, Y = K*I*Z, G*L*W
    U, V = P-Q, t*(P-Q) + d*Q
    err = G*K*(I*J*N*Z-H*L*O*W)
    assert Q*(X-Y)-Y*U == err
    assert Q*(t*(X-Y)+d*Y)-Y*V == t*err
    # Leading coefficients in C times (JL+AFK)/(GO). The second factor
    # has leading coefficient 2. No assumption that C has degree exactly 2.
    _, a, b, i, ell, n, o, omega = ring("a b i ell n o omega", ZZ)
    c2 = i-ell+b-a-n+o
    rhs3 = omega-2*ell-2*a+i-1
    assert 2*c2-rhs3 == 1+i+2*b-omega-2*(n-o)
    print("Split identities, both scaled columns and the formula for twice n-o verified.")


def criterion():
    R, u, v, x, p, q = ring("u v x p q", ZZ)
    a, b = u*p, 1-v*q
    h, D = 1+u**2, 1+v**2
    Y = h*x + (1-2*u)*p - (1-2*v)*q
    omega, Zeta = u**2*x, v**2*Y
    d = q-x+2*b-omega
    # Clear D from L, zeta and the identity omega-zeta=2a+2b+i+ell.
    i, ellbar = q-x-1, Y-D*(p+1)
    assert D*omega-Zeta == D*(2*a+2*b+i)+ellbar
    assert D*d == D*(1-2*a)-ellbar-Zeta

    def I(t):
        return t*(t-1)+(1-t)*x+t*q

    def terms(t):
        Lbar = D*(t*(t-1)+(1-t)*p)+Y*t
        return (t-1)*I(t)*(D*(t-1)+Zeta), t*Lbar*(omega-t)

    Xa, Ya = terms(a)
    Xb, Yb = terms(b)
    Ca, Cb = Xa-Ya, Xb-Yb
    det = Ca*(b*Cb+d*Yb)-Cb*(a*Ca+d*Ya)
    cross = Xa*Yb-Xb*Ya
    e = det.exquo(b-a)
    assert e == Ca*Cb + d*cross.exquo(b-a)
    assert (b-a)*e == det
    # When d=0 this identity still applies, even if a first-column entry is 0.
    assert (e-Ca*Cb).exquo(d) == cross.exquo(b-a)
    support = len(e), max(map(sum, e)), tuple(e.degree(w) for w in R.gens)
    assert support == (1521, 22, (10, 9, 5, 4, 6))
    print("Exact division by b-a. Terms, total degree, degrees in (u,v,x,p,q):", support)

    def top(poly, w, bound, expected):
        assert poly.degree(w) <= bound
        assert poly.coeff_wrt(w, bound) == expected

    for t, X, Yt in ((a, Xa, Ya), (b, Xb, Yb)):
        top(X, x, 2, -h*v**2*(1-t)**2)
        top(Yt, x, 2, h*u**2*t**2)
    top(d, x, 1, -h)
    assert b**2*(1-a)**2-a**2*(1-b)**2 == (b-a)*(a+b-2*a*b)
    top(e, x, 5, h**3*u**2*v**2*(a+b-2*a*b))
    assert 2*(a+b-2*a*b) == 1-(1-2*a)*(1-2*b)
    top(Xa, u, 5, p**3*v**2*x)
    top(Ya, u, 6, p**2*x**2)
    assert Xb.degree(u) <= 2
    top(Yb, u, 4, b**2*x**2)
    top(cross, u, 9, p**3*v**2*x**3*b**2)
    top(d, u, 2, -x)
    top(e, u, 10, p**2*b**2*x**4*D)
    top(Xa, v, 3, 2*q*(a-1)*I(a))
    assert Ya.degree(v) <= 2
    top(Xb, v, 6, -q**4)
    top(Yb, v, 6, -q**4)
    assert Cb.degree(v) <= 5
    top(d, v, 1, -2*q)
    top(e, v, 9, 4*q**5*(1-a)*I(a))
    print("Leading coefficients in x, u and v verified at degrees 5, 10 and 9.")


if __name__ == "__main__":
    split_identities()
    criterion()
