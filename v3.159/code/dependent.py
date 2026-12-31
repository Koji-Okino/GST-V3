"""Dependent quadratics. Plane sextic, singularities, pullback and elimination."""

import limit
from math import prod

import flint as fl
import sympy as s


def plane(a, b, c, r):
    A, B = r * r - 1, r * r - 6 * r + 1
    X = (c - b) * (a - c) * (b - a)
    S = [(c - b) ** 2 * a, (a - c) ** 2 * b, (b - a) ** 2 * c]
    E = 2 * A * sum(S) + B * X
    P = B * E + A * A * X
    return P**2 - 64 * A**3 * E * a * b * c, [2 * A * z + A * sum(S) + B * X for z in S]


def nu(u, v, r):
    z = [u, v, -u - v]
    return [
        (z[i - 2] * z[i - 1] * ((1 - 3 * r) * z[i - 2] + r * (r - 3) * z[i - 1])) ** 2
        for i in range(3)
    ]


F = fl.fmpz_mpoly_ctx.get(("u", "v", "r"))
u, v, r = F.gens()
assert not plane(*nu(u, v, r), r)[0]
print("The three sextics parametrize the zero locus of the plane equation.")

r, h, u, v, a, b, c, t = s.symbols("r h u v a b c t")
w = -u - v
A = r**2 - 1
B = r**2 - 6 * r + 1
R = r**2 - r + 1
t2 = (3 - r) / (1 - 3 * r)
M = s.Matrix([[1, -1 / t, -r], [-r, 1, -1 / r], [-1 / r, -t, 1]])
assert s.cancel(M.det().subs(t, r) + (r + 1) ** 2 * R**2 / r**3) == 0
assert (
    s.cancel(M.det().subs(t, t2) + (r + 1) ** 4 * R / (r**2 * (r - 3) * (3 * r - 1)))
    == 0
)
assert s.cancel((A / B).subs(r, t2) - A / B) == 0
H, C = plane(a, b, c, r)
D = (
    -((3 * r - 1) ** 2) * h**2
    + (4 * r**4 - 6 * r**3 + 12 * r * r - 6 * r + 4) * h
    - r * r * (r - 3) ** 2
)
on = {a: 1, b: h, c: 1 / h}
assert (
    s.cancel(
        h**4 * H.subs(on)
        + 16 * (h - 1) ** 2 * (h + r) ** 2 * ((3 * r - 1) * h + r - 3) ** 2 * D
    )
    == 0
)
assert (
    s.expand(
        s.discriminant(D, h) - 16 * A * A * (r**4 - 3 * r**3 + 8 * r**2 - 3 * r + 1)
    )
    == 0
)
assert s.expand(D.subs(h, -r) + 4 * r * (r + 1) ** 2 * R) == 0
assert (
    s.cancel(
        D.subs(h, -t2) + (r - 3) * (r - 1) ** 2 * (7 * r * r - 2 * r + 7) / (3 * r - 1)
    )
    == 0
)
for t0 in [r, t2]:
    assert all(s.cancel(p.subs(on).subs(h, -t0)) == 0 for p in C[1:])
    assert all(s.cancel(H.diff(y).subs(on).subs(h, -t0)) == 0 for y in [a, b, c])
p, q, d = [
    s.factor(z.subs(on).subs(h, -r)) for z in [H.diff(b, c), H.diff(b, b), H.diff(c, c)]
]
assert (
    s.cancel(
        p * p
        - q * d
        + 4096 * (r - 1) ** 6 * (r + 1) ** 8 * R**2 * (3 * r**2 - 2 * r + 3) ** 2 / r**3
    )
    == 0
)
print(
    "Node determinants, singularity test, both columns and tangent discriminant verified."
)

z = [u, v, w]
U = [
    r * (r + 1) * z[i - 2] ** 2 + 4 * r * z[i - 2] * z[i - 1] + (r + 1) * z[i - 1] ** 2
    for i in range(3)
]
V = [x * x for x in z]
cs = [-r / R] * 3


def verify_pullback(t0):
    column = s.Matrix([cs[i] * V[i] * U[i - 2] * U[i - 1] for i in range(3)])
    assert all(
        s.cancel(a - b) == 0 for a, b in zip(M.subs(t, t0) * column, nu(u, v, r))
    )
    return [U[i] * V[i - 2] * V[i - 1] for i in range(3)]


L = verify_pullback(r)
assert all(
    s.expand(s.discriminant(p.subs(u, 1), v) + 4 * r * (r - 1) ** 2) == 0 for p in U
)
d, e = s.symbols("d e")
G = (r - 1) * (-a * v * v * w - b * w * w * u - c * u * u * v + d * u * v * w)
diff = s.expand(G * G - sum(q * y * y for q, y in zip(L, [a, b, c])))
for i, (f, g, x, alpha, beta) in enumerate(
    [(u, 1, u, a, b), (-1 - v, v, v, b, c), (1, -1 - u, u, c, a)]
):
    linear = s.expand(diff.subs({u: f, v: g}, simultaneous=True)).coeff(x, 1)
    assert s.expand(linear - 2 * alpha * (r - 1) * (alpha - (r - 1) * (beta + d))) == 0
assert (
    s.cancel(
        diff.subs({b: a, c: a, d: (2 - r) * a / (r - 1)})
        + 5 * R * a * a * u * u * v * v * w * w
    )
    == 0
)
print("Equal case excluded by the three linear terms and the remaining coefficient.")

U[1] = (r + 1) ** 2 * u * u + (-r * r + 2 * r + 3) * u * v + (r * r - 4 * r + 3) * v * v
V[0] = A * u * u + (3 * r * r - 2 * r + 3) * (u * v + v * v)
V[2] = A * (u * u + v * v) + (5 * r * r - 2 * r + 1) * u * v
cs[0] = cs[2] = -r * (r - 1) / ((r + 1) ** 3 * R)
cs[1] = -(r - 3) * (3 * r - 1) / (r + 1) ** 2
assert (
    s.expand(s.discriminant(U[1].subs(u, 1), v) + (r - 3) * (r + 1) ** 2 * (3 * r - 1))
    == 0
)
L = verify_pullback(t2)
L = s.Matrix([[s.expand(p.subs(u, 1)).coeff(v, i) for p in L] for i in range(7)])
assert s.factor(L[[0, 2, 6], :].det()) == (r - 3) * (r - 1) ** 3 * (r + 1) ** 8 * R
p = (7 * r * r + 1) / (2 * A)
assert s.cancel(2 * p * L[0, 1] - L[1, 1]) == 0
assert L[0, 0] == L[0, 2] == L[1, 0] == L[1, 2] == 0
assert (
    s.factor(L[0, 1]) == A**2 * (r + 1) ** 2
    or s.cancel(L[0, 1] - A**2 * (r + 1) ** 2) == 0
)
G = 1 + p * v + d * v * v + e * v**3
column = s.Matrix([s.expand(G * G).coeff(v, i) for i in range(7)])
W = L.row_join(column)
e0 = (31 * r**3 - 15 * r * r + 21 * r + 3 - 4 * (r - 3) * A * d) / (8 * (r + 1) * A)
det0 = W[[0, 2, 3, 6], :].det()
assert (
    s.cancel(det0 + 2 * (r - 3) * (r - 1) ** 2 * (r + 1) ** 7 * R * A * (e - e0)) == 0
)
I, J = [s.factor(W[[0, 2, 6, i], :].det().subs(e, e0)) for i in (4, 5)]
Q = 19 * r**4 + 108 * r**3 - 78 * r * r + 108 * r + 19
assert (
    s.cancel(
        s.resultant(I, J, d)
        - 3
        * (r - 3) ** 5
        * (r - 1) ** 8
        * (r + 1) ** 26
        * (3 * r - 1) ** 3
        * R**4
        * (7 * r * r - 2 * r + 7)
        * Q
        / 4096
    )
    == 0
)
print("Mixed cubic, minors and entire resultant verified.")


def mod(h):
    num, den = s.cancel(h).as_numer_denom()
    return s.rem(num * s.invert(den, Q, r), Q, r)


d0 = (-95 * r**3 - 635 * r * r - 1081 * r - 125) / 1408
assert mod(I.subs(d, d0)) == mod(J.subs(d, d0)) == 0
i2, i1, i0 = s.Poly(I, d).all_coeffs()
j2, j1, j0 = s.Poly(J, d).all_coeffs()
assert mod(i2 * j1 - i1 * j2) != 0
c = column.subs({d: d0, e: mod(e0.subs(d, d0))})
coeffs = [mod(z) for z in L[[0, 2, 6], :].inv() * c[[0, 2, 6], :]]
assert all(mod(z) == 0 for z in L * s.Matrix(coeffs) - c)
k, j = [mod(coeffs[i] * cs[i] / (coeffs[1] * cs[1])) for i in [0, 2]]
assert s.expand(247808 * k + 9329 * r**3 + 42711 * r**2 - 101749 * r + 71269) == 0
assert s.expand(247808 * j + 4807 * r**3 + 37641 * r**2 + 29581 * r + 3211) == 0
print("Unique linear gcd in d and both conic parameters verified.")
