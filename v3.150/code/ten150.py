"""A hyperflex at the apex of the ten-mark grid is impossible."""

import limit
import sympy as s

p, t, x, y, z, d, e = s.symbols("p t x y z d e")
D = p**3 + x * p**2 + y * p + z
C = t**3 - t - p
Z = d * (t**2 - s.Rational(2, 3)) + (p + e) * t
S = s.Poly(s.resultant(C, Z, t), p)
R = d * d / 3 + 3 * d * p * (p + e) + (p + e) ** 2
assert S.nth(4) == 1 and S.nth(3) == 3 * e
assert s.expand(S.nth(2) - d**3 - d**2 - 2 * d / 3 - 3 * e**2) == 0
# Verify R via the characteristic polynomial.
w = s.Symbol("w")
assert s.expand(s.resultant(C, w - Z, t) - w**3 + R * w + S.as_expr()) == 0
B = s.rem(s.diff(D, p) ** 2, D, p)
assert s.expand(s.discriminant(B, p) + 3 * s.discriminant(D, p)) == 0
assert (
    s.expand(s.discriminant(R, p) - d**2 * (9 * e**2 - 4 * d - s.Rational(4, 3))) == 0
)

# Triangular substitution in S = D*(p+3e-x).
r = s.Poly(S.as_expr() - D * (p + 3 * e - x), p)
Y = s.expand(r.nth(2) + y)
U = s.expand(r.nth(1).subs(y, Y) + z)
assert not (Y.free_symbols | U.free_symbols) & {y, z}
B = s.Poly(B.subs({y: Y, z: U}), p)
F = [s.expand(r.nth(0).subs(z, U))]
for j in [1, 0]:
    F.append(s.expand((3 * d + 1) * B.nth(j) - s.expand(R).coeff(p, j) * B.nth(2)))
assert [s.degree(f, x) for f in F] == [4, 3, 4]


def strip(poly):
    assert poly
    while True:
        g = s.gcd(poly, d * (3 * d + 1))
        if not s.degree(g, d):
            return poly
        poly = s.exquo(poly, g)


A = [strip(s.resultant(F[i], F[j], x)) for i, j in [(0, 1), (0, 2), (1, 2)]]
print("First three reduced resultant degrees in e:", [int(s.degree(a, e)) for a in A])
G = s.gcd(s.resultant(A[0], A[1], e), s.resultant(A[0], A[2], e))
G = s.Poly(strip(G), d).sqf_part()
H = (d + 2) * (3 * d - 4) * (d * d - 10 * d + 1)
assert s.expand(G.as_expr() * 3 - G.LC() * H) == 0
assert 5 - 2 * s.sqrt(6) > s.Rational(1, 10)
d0 = s.Rational(1, 10)
assert d0**3 + d0**2 + d0 / 2 > s.Rational(1, 18)
print("Reduced squarefree gcd: (d+2)(3d-4)(d^2-10d+1). Hyperflex excluded.")
