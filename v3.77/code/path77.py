"""Exact checks of the five-vertex path argument in GST v3.77.

The symbolic identities, pencil examples and plane remainders are separate.
The examples do not supply ten global pair factors.
"""
from itertools import combinations
import resource

soft, hard = resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS,
                   (min(n for n in (soft, hard, 27_500_000_000) if n >= 0), hard))
if not __debug__:
    raise RuntimeError("Run without -O")

from sympy import Poly, QQ, discriminant, expand, symbols

X, Y = symbols("X Y")


def symbolic_checks():
    # f=b12, g=b23, l=b34, k=b45, M=b15*b24, N=b14*b25.
    f, g, l, k, M, N, B, C = symbols("f g l k M N b13 b35")
    a, b, h, c12, c15, c25 = symbols("a b h c12 c15 c25")
    Q12, Q15, Q52 = c12*f*l*C*k, c15*M*g*l, -c25*N*B*l
    x1, x2, x5 = a*f, b*f*g, h*k
    plane = Q15*x2 - Q12*x5 + Q52*x1
    assert expand(plane - f*l*(c15*b*M*g**2 - c12*h*k**2*C - c25*a*N*B)) == 0

    # The quartic in T=f/k and its repeated-root specialization.
    u, v, c, d, T = symbols("u v c d T")
    quartic = c*(u*T**2 + v)**2 + d*T**2
    assert expand(discriminant(quartic, T) -
                  16*c**2*u**2*v**2*d**2*(d + 4*c*u*v)**2) == 0
    assert expand(quartic.subs(d, -4*c*u*v) - c*(u*T**2 - v)**2) == 0

    # Absorb the proportionality constant of N into s.
    r, s = symbols("r s")
    M0, N0 = u*f**2 + v*k**2, u*f**2 - v*k**2
    residual = M0*g**2 - r*k**2*C - s*N0*B
    assert expand(residual - u*f**2*(g**2 - s*B)
                  - k**2*(v*g**2 - r*C + s*v*B)) == 0


def binary(expr):
    return Poly(expr, X, Y, domain=QQ)


def jac(f, k):
    return f.diff(X)*k.diff(Y) - f.diff(Y)*k.diff(X)


def pencil(n, a, b):
    # Two fibers have a single point of multiplicity n, one at infinity.
    # The other two are squarefree. All calculations are homogeneous.
    L = X + a*Y
    f, k = binary(a*L**n + b*Y**n), binary(L**n + Y**n)
    assert f.gcd(k).total_degree() == 0
    J = jac(f, k)
    assert J == binary((a-b)*n**2*L**(n-1)*Y**(n-1))
    assert J.total_degree() == 2*n-2
    fibers = [f-t*k for t in (a, b, -a, -b)]
    assert all(p.gcd(q).total_degree() == 0 for p, q in combinations(fibers, 2))
    for j, p in enumerate(fibers):
        repeated = p.diff(X).gcd(p.diff(Y))
        assert repeated.total_degree() == (n-1 if j < 2 else 0)
        assert J.rem(repeated).is_zero
        assert jac(p, k) == J

    # With c=u=1, v=ab, the exceptional d gives a square.
    M = f**2 + a*b*k**2
    assert M**2 - 4*a*b*(f*k)**2 == (f**2 - a*b*k**2)**2
    # A different d gives four distinct fibers. Two are squarefree,
    # each of positive degree and coprime to the other three.
    bad = M**2 - (a+b)**2*(f*k)**2
    assert bad == fibers[0]*fibers[1]*fibers[2]*fibers[3]
    assert bad.gcd(bad.diff(X)).gcd(bad.diff(Y)).total_degree() == 2*(n-1)


def plane_modulus(a, b):
    # Internal weights (a,b,a) with b>0. Work on Y=1, preserving degrees.
    n = a+b
    f, k, g, B = [Poly(p, X, domain=QQ) for p in
                  ((X+2)**n, (X+1)**n, X**a, X**(2*a)+1)]
    assert all(p.gcd(q).degree() == 0 for p, q in combinations((f, k, g, B), 2))
    M, N = f**2 + 2*k**2, f**2 - 2*k**2
    modulus = k**2
    assert max(B.degree(), (g**2).degree()) < modulus.degree()
    # No constant s can make M*g^2 - s*N*B vanish modulo k^2.
    # The term r*k^2*b35 is already zero there.
    left, right = (M*g**2).rem(modulus), (N*B).rem(modulus)
    inv = (f**2).invert(modulus)
    assert (left*inv).rem(modulus) == g**2
    assert (right*inv).rem(modulus) == B
    assert not left.is_zero and not right.is_zero and left.monic() != right.monic()
    # Drop coprimality deliberately: b13=b35=g^2, s=1, r=4.
    # This makes the reduced plane equation an identity.
    assert (M*g**2 - 4*modulus*g**2 - N*g**2).is_zero


if __name__ == "__main__":
    symbolic_checks()
    count = controls = 0
    for n in range(1, 9):
        for a, b in ((1, 2), (2, 3), (2, 5)):
            pencil(n, a, b)
            count += 1
    for a in range(1, 7):
        for b in range(1, 6):
            plane_modulus(a, b)
            controls += 1
    print("Symbolic checks: plane cancellation, quartic discriminant, square case, remainder.")
    print(f"Homogeneous pencils: {count}, degrees 1 through 8. Fiber checks: {4*count}.")
    print(f"Exceptional squares: {count}. Four distinct fibers giving a nonsquare: {count}.")
    print(f"Plane tests modulo k^2: {controls} incompatible pairs of remainders.")
    print(f"Dropping coprimality: {controls} synthetic identities. No global input is asserted.")
