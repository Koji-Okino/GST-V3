"""Derive the two quartics, their Sylvester determinant and both smaller cases."""

import limit
import sympy as S
from construction import X, parameters

s, x, w, k = S.symbols("s x w k")
P, Q, d, f = s + x, s, s + 1, s + w
J, N = s + x + 1 - 3 * k, -3 * s - x / k
W = J * Q
R = d**2 - k * P
a, c = -(W * d + P * R) / 4, -(d * N + P**2) / 4
A, C = a * P, c * R
L = d * P**2 + (2 * k * P - d**2) * N
h = k * x * w
assert S.expand(4 * (C - A) - d * L) == 0
assert S.expand(-4 * a * c * d - W * (A + C) - P * R * L / 4) == 0
B = A + h * d * L / (4 * f)
assert S.cancel(B.subs(s, 0)) == 0
assert (
    S.cancel(
        (4 * S.diff(B, s) + J * P * R).subs(s, 0)
        - x * (1 - k * x) * (3 * k * w + w * x - 2 * w - x) / w
    )
    == 0
)
T, rem = S.div(L, 4 * f, s)
assert S.expand(rem - L.subs(s, -w)) == 0
delta = w * x - 2 * w - x


def clear(g):
    return S.Poly(S.cancel(g.subs(k, -delta / (3 * w))), w, x, domain=S.ZZ).as_expr()


E = clear(-delta * rem)
G = clear(-4 * x * delta * (2 * A / h + d * T).subs(s, -w))
assert [(S.degree(p, x), S.degree(p, w)) for p in (E, G)] == [(3, 4), (4, 4)]
for name, p in [("E", E), ("G", G)]:
    print(
        name,
        "descending w, then x",
        [
            [int(z) for z in S.Poly(b, x).all_coeffs()]
            for b in S.Poly(p, w).all_coeffs()
        ],
    )
mat = []
for p in (E, G):
    row = S.Poly(p, w).all_coeffs()
    for i in range(4):
        mat.append([0] * i + row + [0] * (3 - i))
det = S.Matrix(mat).det(method="domain-ge")
m, n, l = [p.as_expr().subs(X, x) for p in parameters()]
assert S.expand(det + 768 * x**4 * (x - 1) * m) == 0
assert S.expand(det - S.resultant(E, G, w)) == 0
for prime, degs in [(347, [16]), (163, [1, 15]), (73, [2, 3, 11])]:
    p = S.Poly(m, x, modulus=prime)
    assert p.degree() == 16 and p.is_sqf
    assert sorted(f.degree() for f, j in p.factor_list()[1]) == degs
    print("prime", prime, degs)
assert S.gcd(l, m) == 1
sr = S.subresultants(E, G, w)
assert S.degree(sr[-2], w) == 1
aa, bb = S.Poly(sr[-2], w).all_coeffs()
assert S.gcd(aa, m) == 1 and S.rem(aa * n + bb * l, m, x) == 0
assert all(
    S.rem(S.together(p.subs(w, n / l)).as_numer_denom()[0], m, x) == 0 for p in [E, G]
)
print("8 by 8 determinant and unique ratio verified.")
# Also compute the monic gcd directly over the field.
K = S.QQ.alg_field_from_poly(S.Poly(m, x), alias="alpha")


def field_poly(p):
    a = S.Poly(0, w, domain=K)
    for (i, j), coef in S.Poly(p, w, x).terms():
        a += S.Poly.from_dict({(i,): K.unit**j * K.convert(coef)}, w, domain=K)
    return a


assert field_poly(E).gcd(field_poly(G)) == field_poly(l * w - n).monic()
print("Field gcd in w is the printed linear relation.")

u, t, H = S.symbols("u t H")
z = (u * u - 2 * u + 3) / 2
L = 3 * t - u * u
c = t - u
p = c * c - t * L
q = t - z
J = t / 2 + H
r = -J * L - p * (t / 2 + H * (1 - z / u**2))
assert S.expand(p + L + 2 * t * q) == 0
one = (r - t * J * q).subs(t, u)
two = (-2 * t * r + 2 * J * c * c).subs(t, z)
m = u**3 - u**2 - u + 3
b = -(u**2) * (u - 1) / (2 * (u - 3))
assert S.cancel(4 * one + (u - 3) * (2 * H * (u - 3) + u**3 - u**2)) == 0
assert S.cancel(4 * two.subs(H, b) + u * (u - 3) * (u - 1) * m) == 0
assert S.rem(S.together(b + S.Rational(1, 2)).as_numer_denom()[0], m, u) == 0
assert S.discriminant(m, u) == -172 and S.Poly(m, u).is_irreducible
print("Cubic profile: two substitutions, irreducibility, discriminant -172.")

v = S.Symbol("v")
j = (1 - v) / (2 * x)
a, c = t - x, t - v * x
N = v - 2 * j * t
q = S.cancel(t + N * a / (2 * j))
J = j * t + H
W = 2 * j * j * t - 4 * j * H / (x * v)
U, rem = S.div(S.cancel((q * W - 3 * J) / (2 * j)), a, t, domain="EX")
p = S.cancel(a * c * U - t * J * q)
f = S.cancel(2 * x * (q * W - 2 * J).subs(t, v / (2 * j)))
g = S.cancel(2 * v * x * (q * W - 3 * J).subs(t, x))
k = S.cancel(2 * v * x * (p.expand().coeff(t, 3) + 1))
assert S.cancel(2 * j * rem - g / (2 * v * x)) == 0
assert S.degree(p, t) == 3
assert all(S.degree(a, H) == 1 for a in (f, g, k))
R, T = [S.cancel(S.resultant(f, a, H) / (2 * v * x)) for a in (g, k)]
assert S.expand(R - (v**2 * x - 4 * v**2 - 8 * v * x + 4 * v + 4 * x)) == 0
assert S.expand(T - (v - 2) * (v * x + 2 * v + 2 * x)) == 0
assert S.factor(S.resultant(R, T, x)) == 6 * v**2 * (v - 2) ** 2
assert S.expand(R.subs(v, 2) + 8 * (x + 1)) == 0
assert S.solve(g.subs({v: 2, x: -1}), H) == [S.Rational(1, 2)]
assert J.subs({v: 2, x: -1, H: S.Rational(1, 2), t: -1}) == 0
print("Excluded profile: linear tests, resultant 6*v^2*(v-2)^2, collision at -1.")
