"""Exact differential and local algebra checks for GST v3.85."""

from rebuild import ROOT  # Apply the common address-space limit before loading SymPy.
from math import isqrt

import sympy as sp

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

X, Y, Z = sp.symbols("X Y Z")
POINT = sp.Matrix([X, Y, Z])
SHIFT = sp.Rational(7, 66)


def same(left, right):
    """Compare rational functions over the rationals."""
    assert sp.cancel(left - right) == 0, (left, right)


def differential():
    """Check homogeneity, the radial direction and the affine equation."""
    A = (3*X + Z)*(15859800*X**2 + 2147580*X*Z - 158639*Z**2 - 69696*Y**2)
    B = ((405*X**2 + 198*X*Z - Z**2)*(29370*X**2 + 4813*X*Z - 336*Z**2)
         - 72*(11*X - 6*Z)*(66*X - 7*Z)*Y**2)
    C0 = (8755560*X**3 + 1478433*X**2*Z + 205920*X*Y**2
          - 126725*X*Z**2 - 12096*Y**2*Z + 1344*Z**3)
    omega = sp.Matrix([Y*A, -4*B, Y*C0])
    for entry in omega:
        terms = sp.Poly(entry, X, Y, Z, domain=sp.ZZ).monoms()
        assert terms and all(sum(exponents) == 4 for exponents in terms)
    same(omega.dot(POINT), 0)
    assert B.subs({X: 1, Y: 0, Z: 0}) == 11894850

    w, j, q, dw, dq = sp.symbols("w j q dw dq")
    affine = {X: w, Y: q, Z: 1}
    A0 = A.subs(affine).subs(q**2, j)
    B0 = B.subs(affine).subs(q**2, j)
    # Multiplication by q turns q dq into dj/2.
    left = q*omega.subs(affine).dot(sp.Matrix([dw, dq, 0]))
    right = (j*A0*dw - 2*B0*(2*q*dq)).subs(j, q**2)
    same(left, right)
    print("Quartic coefficients, Euler identity and affine differential verified.")
    return omega, w, j, A0, B0


def cancellation(omega):
    """Substitute the shifted coordinates with all first derivatives free."""
    K = sp.Symbol("K")
    shifted = sp.Matrix([omega[0], omega[1], omega[2] + SHIFT*omega[0]])
    shifted = shifted.subs(X, K + SHIFT*Z)
    # These are exactly the terms with fewer than three factors of K and Z.
    low = []
    for entry in shifted:
        poly = sp.Poly(entry, K, Y, Z, domain=sp.QQ)
        low.append(sum(c*K**a*Y**b*Z**d for (a, b, d), c in poly.terms() if a+d < 3))
    same(low[0], Y**3*(-209088*K - 91872*Z))
    same(low[1], Y**2*(209088*K**2 - 91872*K*Z))
    same(low[2], 183744*K*Y**3)

    R, P, H, N, c = sp.symbols("R P H N c")
    dR, dP, dH, dN, dC = sp.symbols("dR dP dH dN dC")
    # c^2 = C. The identity below checks cancellation of the dR terms.
    k, z = R**2*c*H, R*c*P
    values = sp.Matrix([k, N, z])
    rates = sp.Matrix([dR, dP, dH, dN, dC/(2*c)])
    deriv = values.jacobian([R, P, H, N, c])*rates
    same(z*deriv[0] - 2*k*deriv[2],
         R**3*(c**2*(P*dH - 2*H*dP) - H*P*dC/2))

    # Check the full pullback, including every term involving dC or dR.
    form = shifted.subs({K: k, Y: N, Z: z}).dot(deriv)
    raw = sp.Poly(sp.cancel(form), R, c, P, H, N, dR, dP, dH, dN, dC, domain=sp.QQ)
    assert min(exps[0] for exps in raw.monoms()) == 3
    assert all(exps[1] % 2 == 0 for exps in raw.monoms())
    print("Full pullback is polynomial in C and divisible by R^3.")


def singleton(omega):
    """Test the corrected first derivative before any dehomogenization."""
    a, z, da, dz = sp.symbols("a z da dz")
    L = z*(a - 8*z)
    J = a**2 - 10*a*z + 11*z**2
    I = 3*(a**2 - 4*a*z + 8*z**2)
    v = a*sp.Matrix([L, J, I])
    ordinary = v.diff(a)*da + v.diff(z)*dz
    tangent = ordinary - sp.Matrix([(a - 4*z)*(a*dz - z*da), 0, 0])
    restricted = omega.subs(dict(zip(POINT, v)))
    same(restricted.dot(tangent), 0)
    assert sp.expand(restricted.dot(ordinary)) != 0

    # Compute derivatives of X/Z and Y/Z directly from the homogeneous jet.
    r, dr = sp.symbols("r dr")
    chart = {a: r*z, da: dr*z + r*dz}
    derivatives = [sp.cancel(((tangent[i]*v[2] - v[i]*tangent[2])/v[2]**2).subs(chart))
                   for i in (0, 1)]
    H = r**2 - 4*r + 8
    J0 = r**2 - 10*r + 11
    same(derivatives[0], 8*(r**2 - 4)*dr/(3*r*H**2))
    same(derivatives[1], 2*(r - 3)*(r + 2)*dr/H**2)
    same(derivatives[0], (sp.diff((r - 8)/(3*H), r) + (r - 4)/(3*r*H))*dr)
    same(derivatives[1], sp.diff(J0/(3*H), r)*dr)
    assert sp.gcd(J0, r*H*(r**2 - 4)) == 1
    # At J = 0 the coefficient of dr in dw is finite and nonzero.
    # Hence dw = 0 implies dr = dq = 0 and j = q^2 has order at least four.
    print("Singleton tangent, both quotient derivatives and the J = 0 test verified.")


def indicial_ratios(w, j, A, B):
    """Work modulo each irreducible quadratic of the zero fibre."""
    F = 405*w**2 + 198*w - 1
    G = 29370*w**2 + 4813*w - 336
    B0 = B.subs(j, 0)
    B1 = sp.diff(B, j)
    A0 = A.subs(j, 0)
    same(B0, F*G)
    same(B1, -72*(11*w - 6)*(66*w - 7))
    assert sp.Poly(B0, w).is_sqf
    assert sp.gcd(B0, B1*A0) == 1
    assert sp.gcd(F, 108*w + 21) == 1

    # For each quadratic, s is the indicated affine polynomial in its root.
    # Check s^2 and the ratio without division in the quadratic extension.
    cases = [
        (F, 15*w + sp.Rational(11, 3), 14, sp.Rational(19, 20), sp.Rational(9, 140)),
        (G, 58740*w + 4813, 62638249, sp.Rational(1, 20), -sp.Rational(9047, 1252764980)),
    ]
    for factor, s, radicand, center, slope in cases:
        assert isqrt(radicand)**2 < radicand
        assert sp.degree(s, w) == 1 and slope != 0
        assert sp.rem(s**2 - radicand, factor, w, domain=sp.QQ) == 0
        identity = A0 - 2*sp.diff(B0, w)*(center + slope*s)
        assert sp.rem(identity, factor, w, domain=sp.QQ) == 0

    # Independent elimination of w gives the two polynomials following (41).
    t = sp.Symbol("t")
    relation = 2*t*sp.diff(B0, w) - A0
    for f, expected in [(F, 560*t**2 - 1064*t + 473),
                        (G, 626382490*t**2 - 62638249*t - 480249)]:
        resultant = sp.Poly(sp.resultant(f, relation, w), t, domain=sp.QQ)
        assert resultant.monic() == sp.Poly(expected, t, domain=sp.QQ).monic()
        assert resultant.is_irreducible
    print("Both resultants following (41) agree up to scale and are irreducible over QQ.")

    q = sp.Symbol("q")
    conic = 72*q**2 - (108*w + 21)*q + F
    discriminant = sp.discriminant(conic, q).subs(w, SHIFT)
    assert discriminant == -sp.Rational(728271, 121)
    print("Four simple roots, nonvanishing factors and four irrational ratios verified.")
    print("Conic discriminant at w = 7/66 is -728271/121.")


if __name__ == "__main__":
    coefficients, w, j, A, B = differential()
    cancellation(coefficients)
    singleton(coefficients)
    indicial_ratios(w, j, A, B)
