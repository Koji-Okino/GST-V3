"""Elimination for the exchange symmetry in the cube criterion."""

import limit
import sympy as s

t, u, v, c, r = s.symbols("t u v c r")
a = c * c - 2
b = (a + 1) / (a - 1)
d = 1 + u * t + v * t * t
L = a + 2 + (2 - a) * t
k = L - 1 - t
assert s.cancel(k**2 - 4 * t - (a - 1) ** 2 * (t - 1) * (t - b * b)) == 0
n = s.factor(
    -3 * d
    + (t - 1)
    * ((c - 2) * (1 - t / b**2) + (3 - b) * d.subs(t, b * b) * t / (b**2 * (b**2 - 1)))
)
for z, val in [(0, -1 - c), (1, -3), (b * b, -b)]:
    assert s.cancel(n.subs(t, z) - val * d.subs(t, z)) == 0
D = (t - b * b) * (1 - t)
h = s.cancel((L * d * d - (n + d) ** 2) / (D * t))
w = s.cancel((t * L * d * d - (n + t * d) ** 2) / D)
g = (r - 3 / r) / 2
f = (r + 3 / r) / 2


def sub(z):
    return s.factor(s.cancel(s.factor(z).subs(c, f)))


w4, w3, w2, w1, w0 = [sub(z) for z in s.Poly(w, t).all_coeffs()]
h2, h1, h0 = [sub(z) for z in s.Poly(h, t).all_coeffs()]
B0 = g**2 / (f - 1)
B2 = v * g
B1 = s.cancel(w3 / (2 * B2))
assert s.cancel(B0**2 - w0) == s.cancel(B2**2 - w4) == 0
lin = s.factor(w1 - 2 * B0 * B1)
m = r * r - 2 * r + 3
assert (
    s.cancel(
        lin.diff(u)
        - (r - 3) ** 3
        * (r + 1) ** 3
        * (r * r - 3) ** 3
        / (8 * r**3 * m * (r**4 - 2 * r * r + 9))
    )
    == 0
)
z = s.factor(-lin.subs(u, 0) / lin.diff(u))


def cut(e):
    return s.cancel(e.subs(u, z))


bf = s.factor(cut(w2) - cut(B1) ** 2 - 2 * B0 * B2)
cf = s.factor(cut(h1) ** 2 - 4 * cut(h2) * cut(h0))
# Every reduced denominator has one strict sign on r > 3, v > 0.
for expr in (w4, w3, w2, w1, w0, h2, h1, h0, B1, lin, z, bf, cf):
    den = s.denom(s.factor(s.cancel(expr)))
    assert all(q > 0 for q in s.Poly(den.subs(r, r + 3), r, v).coeffs())
print("Exchange test: 13 reduced denominators certified positive.")
F, G = [s.fraction(q)[0] for q in (bf, cf)]
assert s.degree(F, v) == 1 and s.degree(G, v) == 4
res = s.factor(s.resultant(F, G, v))
assert (
    s.cancel(
        res
        + (r - 3) ** 26
        * (r - 1) ** 8
        * (r + 1) ** 14
        * (r * r - 3) ** 16
        * m**12
        * (r**3 + 3 * r * r - 5 * r + 9) ** 3
        * (7 * r**3 - 3 * r * r - 3 * r - 9)
    )
    == 0
)
print(
    "Symmetric cube: quadratic interpolation, square tests, elimination and resultant verified."
)
print(res)
