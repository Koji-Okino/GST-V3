"""Octic 111002001233112. Solve the three linear equations with a product variable."""

import limit
from sympy.polys.rings import ring
from functools import reduce
from itertools import combinations
from math import prod
import sympy as S

t, x, j, m, s = S.symbols("t x j m s")
k = m - 1
T = (m + 1) * t + k * x * x
N = k * T
a = t - x
y = (2 * k * x + m + 1 - k * x * x) / (2 * m)
b = t - y
c = m * t * b - k * a * a
L = S.expand(a * a * N - m * m * b * b * t)
w = j * y / (k * x)
J = t + j
e = 2 * (t - w)
R = 2 * J * a * b + c * e
v = -j * x * y * s / (k**2 * x**4)
U = S.factor(R * (s - t) - 4 * (t - v) * L).as_numer_denom()[0]


def num(f):
    return S.factor(S.cancel(f).as_numer_denom()[0])


V = num((J * a * b - c * e).subs(t, s))
Z = num(L.subs(t, s))
M = [S.factor(S.expand(U).coeff(t, i)) for i in [1, 2, 3]] + [V]
js = S.symbols("js")
mat, rhs = S.linear_eq_to_matrix(
    [u.expand().subs(j * s, js) for u in M[:3]], [j, s, js]
)
D = S.factor(mat.det())
N1, N2, N3 = [S.factor(v) for v in mat.adjugate() * rhs]
L0 = S.factor(S.gcd(D, N1))

assert S.expand(m * t * b + c - (t - 1) * T) == 0
assert S.expand(t * t * m * m * b * b - c * c - (t - 1) * a * a * N) == 0
assert S.Poly(L, t).LC() == -1
assert S.degree(U, t) == 3 and U.subs(t, 0) == 0
Z0 = (x - 1) ** 2 * k**4 * x**5 * (k * x + m + 1) ** 3
assert S.cancel(L0 / Z0).is_Rational


def clean(f):
    return S.Poly(f, m, x).exquo(S.Poly(L0, m, x)).as_expr()


D, N1, N2, N3 = [clean(f) for f in [D, N1, N2, N3]]
assert S.cancel(
    D / (((3 * m - 1) * x + m + 1) * (-2 * m * m * x + k * x * x + 2 * x - m - 1))
).is_Rational
print("Three equations linear in j, s and js. Common divisor and determinant verified.")
w0 = S.symbols("v")
G = S.groebner([D, N1, N2, N3, w0 * x * (x - 1) - 1], w0, m, x, domain=S.QQ)
assert list(G) == [
    w0 + 9 * x / 40 + S.Rational(3, 20),
    m - x / 8 - S.Rational(1, 2),
    x * x - 2 * x + S.Rational(8, 3),
]


def red(u):
    return sum(
        G.reduce(S.expand(c))[1] * j**i * s**b for (i, b), c in S.Poly(u, j, s).terms()
    )


A = [red(f) for f in M + [Z]]
assert list(S.groebner([*list(G), *A], w0, j, s, m, x, domain=S.QQ)) == [1]
print("Singular determinant gives the unit ideal.")


def strip(f):
    u = S.Poly(f, m, x, domain=S.QQ)
    assert u
    v = S.Poly(D * x * k * (k * x + m + 1), m, x, domain=S.QQ)
    while True:
        h0 = u.gcd(v)
        if not h0.total_degree():
            return u.as_expr()
        u = u.exquo(h0)


K = strip(D * N3 - N1 * N2)
H = strip(
    sum(a * N1**i * N2**b * D ** (4 - i - b) for (i, b), a in S.Poly(V, j, s).terms())
)
assert S.Poly(K, m, x).degree_list() == (7, 7)
assert S.Poly(H, m, x).degree_list() == (13, 14)
elim = S.resultant(K, H, m)
F6 = x**6 - 20 * x**5 + 76 * x**4 - 158 * x**3 - 253 * x * x + 120 * x - 16
f2 = 3 * x * x - 6 * x + 8
f3 = 3 * x**3 - x * x - 3 * x - 1
target = (
    x**41
    * (x - 5)
    * (x - 2)
    * (x - 1) ** 87
    * (3 * x + 1)
    * (10 * x - 1)
    * f2**6
    * f3**2
    * F6
)
assert S.Poly(elim, x).monic() == S.Poly(target, x).monic()
print("Bidegrees (7, 7) and (13, 14). Resultant and all exponents verified.")


def fiber(f):
    return S.groebner([f, K, H], m, x, domain=S.QQ)


assert all(fiber(f)[0] == m - 1 for f in [x - 5, x - 2])
assert all(list(fiber(f)) == [1] for f in [3 * x + 1, f3])
assert list(S.groebner([f2, K, H, w0 * D - 1], w0, m, x, domain=S.QQ)) == [1]
assert list(fiber(10 * x - 1)) == [m + S.Rational(9, 16), x - S.Rational(1, 10)]
p0 = {m: -S.Rational(9, 16), x: S.Rational(1, 10)}
assert D.subs(p0)
assert (N1 / D).subs(p0) == S.Rational(1, 8)
assert (w.subs(j, N1 / D) - x).subs(p0) == 0
g = fiber(F6)
assert len(g) == 2 and g[1] == F6 and S.diff(g[0], m) == 1
assert (
    S.expand(
        2646012 * g[0]
        - 2646012 * m
        + 11100 * x**5
        - 208093 * x**4
        + 564032 * x**3
        - 703947 * x**2
        - 5040504 * x
        + 545812
    )
    == 0
)
print("Exceptional fibers excluded. Sextic fiber linear in m.")
for prime, pattern in [(11, [6]), (19, [1, 2, 3]), (29, [1, 5])]:
    red = S.Poly(F6, x, modulus=prime)
    assert red.degree() == 6 and red.is_sqf
    assert sorted(t.degree() for t, i in red.factor_list()[1]) == pattern
print("Squarefree modular degrees at 11, 19, 29 give 6, 1+2+3, 1+5.")
P = S.Poly(F6, x)
field = S.QQ.alg_field_from_poly(P)
r0 = field.unit


def lift(a):
    return sum(
        (
            field.convert(c) * r0**i
            for (i,), c in S.Poly(g.reduce(S.expand(a))[1], x).terms()
        ),
        field.zero,
    )


j0, s0 = lift(N1) / lift(D), lift(N2) / lift(D)
m0 = lift(m)
u = r0
v = (2 * (m0 - 1) * u + m0 + 1 - (m0 - 1) * u * u) / (2 * m0)
R, t = ring("t", field)
a = t - u
b = t - v
c = m0 * t * b - (m0 - 1) * a * a
J = t + j0
e = 2 * (t - j0 * v / ((m0 - 1) * u))
N = (m0 - 1) * ((m0 + 1) * t + (m0 - 1) * u * u)
Y0 = s0 - t
d = (a * a * N - m0 * m0 * t * b * b).exquo(Y0)
p = (J * b * c - a * N * e).exquo(Y0)
q = (J * a * c - m0 * m0 * t * b * e).exquo(Y0)
r = (J * a * b - c * e).exquo(Y0)
A, B, C = a * p, b * q, c * r
assert B - A == d * e and C - A == t * d * e
X, Y, Z = C * (A + B), B * (A + C), A * (B + C)
H = J * X + p * q * c * e
assert H - J * Y == m0 * m0 * t * p * b * r * e and H - J * Z == a * q * r * e * N
assert [k.degree() for k in [H, X, Y, Z, J]] == [8, 8, 7, 7, 1]
assert (X - Z) * (X + Z - Y) == t * (Y - Z) * (Y + Z - X)


def gcd(fs):
    return reduce(lambda a, b: a.gcd(b), fs).monic()


ff = [H, R.zero, J * X, J * Z, J * Y]
assert gcd(ff) == R.one
ts = [(x0 - y1) * (y1 - z) * (z - x0) for x0, y1, z in combinations(ff, 3)]
gcdp = gcd(ts)
assert len(ts) == 10 and all(ts) and max(t.degree() for t in ts) == 26
assert gcdp.degree() == 17 and gcd([gcdp, gcdp.diff(t)]) == R.one
tags = list("12345") + ["".join(i) for i in combinations("12345", 2)]
facs = dict(zip("1 35 24 34 25 45 23 12 2 15".split(), [J, a, p, b, q, c, r, d, e, t]))
assert prod(facs.values()).monic() == gcdp
word = ""
for tag in tags:
    s0 = [
        ff[i] - ff[k]
        for i, k in combinations(range(5), 2)
        if (str(i + 1) in tag) == (str(k + 1) in tag)
    ]
    finite = gcd(s0)
    inf = min(9 - t.degree() for t in s0)
    assert finite == facs.get(tag, R.one).monic()
    assert inf == int(tag == "3")
    word += str(finite.degree() + inf)
assert word == "111002001233112"
print(word, "primitive, ten products, maximum degree 26 and squarefree gcd 17 + 1.")


def disc(f):
    v, w, z, l = [f.get((i,), field.zero) for i in [3, 2, 1, 0]]
    h = (
        w * w * z * z
        - 4 * v * z * z * z
        - 4 * w * w * w * l
        - 27 * v * v * l * l
        + 18 * v * w * z * l
        if v
        else z * z - 4 * w * l
    )
    return S.Poly.from_list(h.to_list(), x, domain=S.QQ)


bits = [v for v in tags if v in facs and facs[v].degree() >= 2]
assert bits == ["12", "23", "24", "25", "45"]
ds = [disc(facs[v]) for v in bits]
rows = []
for (lo, hi), mu in P.intervals(eps=S.Rational(1, 10**100)):
    assert mu == 1 and all(d0.count_roots(lo, hi) == 0 for d0 in ds)
    sig = [int(S.sign(d0.eval(lo))) for d0 in ds]
    mask = sum(2**i for i, v in enumerate(sig) if v < 0)
    print("Discriminant signs", sig, "mask", mask, "rho", 18 - 2 * mask.bit_count())
    rows.append(mask)
assert rows == [9, 0]
print("Classes C 6, R 2, Q 0. Minimum degree 6, group S6.")
