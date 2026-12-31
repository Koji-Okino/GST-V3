"""Four values and one derivative of the all-even cubic, over Q."""
import limit
from itertools import combinations
from math import prod

import even151 as prev

r, k, l, x = prev.R.gens()
one = prev.R.constant(1)


class Fraction:
    """Rational functions with polynomial gcd cancellation over Q."""

    def __init__(self, numerator, denominator=one):
        if isinstance(numerator, Fraction):
            self.a, self.b = numerator.a, numerator.b
            return
        a, b = numerator * one, denominator * one
        assert b
        g = a.gcd(b)
        self.a, self.b = a / g, b / g

    def __add__(self, other):
        v = Fraction(other)
        return Fraction(self.a*v.b + self.b*v.a, self.b*v.b)

    __radd__ = __add__

    def __neg__(self):
        return Fraction(-self.a, self.b)

    def __sub__(self, other):
        return self + (-Fraction(other))

    def __mul__(self, other):
        v = Fraction(other)
        return Fraction(self.a*v.a, self.b*v.b)

    __rmul__ = __mul__

    def __truediv__(self, other):
        v = Fraction(other)
        return Fraction(self.a*v.b, self.b*v.a)

    def __rtruediv__(self, other):
        return Fraction(other) / self

    def evaluate(self, poly):
        """Substitute self for x in poly."""
        n = int(poly.degrees()[3])
        assert n >= 0
        return Fraction(sum(prev.coef(poly, 3, j)*self.a**j*self.b**(n-j)
                            for j in range(n+1)), self.b**n)


def residuals(forms, P, E, L, omega):
    # The first three factors are f_1,f_2,f_3, the next three g_1,g_2,g_3.
    N = x*(x-1)
    signs = [1, 1, 1, -1, -1, -1]
    roots = [Fraction(-t.subs({'x': 0}), t.derivative('x')) for t in forms]
    value = [z.evaluate(P)*eps/z.evaluate(N) for z, eps in zip(roots, signs)]
    all_det = prod(prev.det(t, u) for t, u in combinations(forms, 2))
    forbidden = omega*all_det

    def discrepancy(i, others):
        at = roots[i].evaluate
        # The sign multiplies the entire expression for (N K_0)'.
        pi = at(P)
        ni = at(N)
        assert pi.a and ni.a and not at(L).a
        assert (ni*value[i] - pi*signs[i]).a == 0
        dP = at(P.derivative('x'))
        correction = at(E)*at(L.derivative('x'))*32*prev.A**3
        dN = at(N.derivative('x'))
        target = ((dP - correction/pi)*signs[i] - dN*value[i])/ni
        # Verify directly in the derivative of the squared equation.
        lhs = ni*value[i]*(ni*target + dN*value[i])
        assert (lhs - pi*dP + correction).a == 0
        # Differentiate the four Lagrange basis polynomials at the first node.
        difference = target - value[i]*sum(1/(roots[i]-roots[j]) for j in others)
        for j in others:
            difference -= value[j]/(roots[j]-roots[i])*prod(
                (roots[i]-roots[t])/(roots[j]-roots[t]) for t in others if t != j)
        # Every denominator comes from a root, N, P or a node difference.
        assert prev.sat(difference.b, forbidden*pi.a).is_constant()
        return prev.sat(difference.a, forbidden)

    left = discrepancy(0, (1, 2, 5))
    right = discrepancy(5, (0, 3, 4))
    assert left.degrees() == right.degrees() == (19, 8, 8, 0)
    assert left.compose(r, l, k, x) == right
    delta = (left-right)/(k-l)
    assert delta*(k-l) == left-right
    S = prev.sym(delta)
    assert S.degrees() == (19, 5, 7, 0)
    assert S.compose(r, k+l, k*l, x) == delta
    return S


def derive():
    f, g, X, P, J = prev.model(False)
    L = prod(f+g)
    E = 2*prev.A*sum(X[i]**2*f[i]*g[i] for i in range(3)) + prev.B*prod(X)
    assert P == prev.B*E + prev.A**2*prod(X)
    assert P**2-64*prev.A**3*E*L == (x*(x-1))**2*J
    omega = prev.base*prod(t.subs({'x': 0})*t.subs({'x': 1})*t.derivative('x')
                           for t in f+g)
    omega *= prod(prev.det(f[i],g[i])*prev.det(f[i],f[i-1])*prev.det(g[i],g[i-1])
                  for i in range(3))
    S = residuals(f+g, P, E, L, omega)
    print("Both derivative identities and transposition verified. Tridegrees (19,8,8), (19,5,7).")
    d, q = prev.moments(f, g, P, False)
    a, b = [prev.sat(v, omega) for v in d[:2]]
    U, V, q = prev.sym((a+b)/(k-l)), prev.sym(a-b), prev.sym(q)
    # From here k denotes s and l denotes p, as in even151.py.
    p = l
    D, = [z for z, e in U.resultant(V, 'k').factor()[1]
          if z.degrees() == (28, 0, 15, 0) and e == 1]
    print("Recovered the (28,15) factor of the two moment equations.")
    c = 3*r**2-2*r+3
    C = (1-r)**3 + r*c*p
    H = (r-3)**2*c**2*p**4*r**4*(r+p)**4*(r**2*p-1)**5
    H *= (r+1)**6*(r-1)**12*(3*r-1)**12
    H2 = H*(r**2-r+1)*(r**2*p-1)*(r+1)**2
    factors = []
    for T, mult, deg, adeg in [(U, H, (178, 51), (103, 33)),
                               (V, H2, (180, 56), (99, 37))]:
        Z = T.resultant(S, 'k')
        assert Z.degrees() == (deg[0], 0, deg[1], 0), Z.degrees()
        fac = Z.factor()[1]
        A, = [z for z,e in fac if (z.degrees()[0],z.degrees()[2]) == adeg and e == 1]
        B, = [z for z,e in fac if z.degrees() == (9, 0, 2, 0) and e == 2]
        unit = Z/(A*B**2*C*mult)
        assert unit and unit.is_constant()
        factors.append((A, B))
        print("Resultant", deg, "has complete factorization with large factor", adeg)
    (A1, B), (A2, B2) = factors
    assert B == B2
    print("The repeated (9,2) factor is shared.")
    return A1, A2, B, D, U, V, q, S


if __name__ == "__main__":
    derive()
