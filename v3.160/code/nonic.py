"""The octic for profile 111002001123123. Exact projection, lifting and signs."""

import limit
from math import prod
from itertools import combinations
from functools import reduce
import sympy as s
from sympy.polys.rings import ring

T, j, Y, W = s.symbols("z j y w")
P = -1 - 2 * j
h = 2 * W / (P * Y)
J = j * (T + h)
b = T - 1
r = T - Y
e = 2 * (T - W)
L = -j * T - 3 / (2 * W)
p = (b**2 - L * e) / P
d = s.cancel((2 * J * r * b + j * p * e) / P)
assert s.degree(d, T) == 2
lead = s.factor(s.expand(d).coeff(T, 2))
x = 1 / lead
ell = -3 / (2 * W * j)
S = b * b + (x * T - 1) * L * e


def numerator(f):
    n, m = s.cancel(f).as_numer_denom()
    allowed = j * W * Y * P * lead.as_numer_denom()[0]
    assert all(s.rem(allowed, k, j, Y, W) == 0 for k, _ in s.factor_list(m)[1])
    a = s.Poly(n, j, Y, W, domain=s.ZZ).primitive()[1]
    return s.sign(a.LC()) * a.as_expr()


A, B, C = map(
    numerator,
    [
        (J * P * r + j * b * e).subs(T, ell),
        S.subs(T, Y),
        (j * e * s.diff(S, T) - 2 * P * J * b).subs(T, Y),
    ],
)
assert [s.Poly(f, Y, W, j).degree_list() for f in [A, B, C]] == [
    (2, 2, 2),
    (3, 4, 3),
    (4, 5, 3),
]


def strip(f):
    g = s.Poly(f, Y, j, domain=s.QQ)
    assert g
    while True:
        u = g.gcd(s.Poly(j * Y * (Y - 1), Y, j, domain=s.QQ))
        if not u.total_degree():
            return g.as_expr()
        g = g.exquo(u)


fs = [strip(s.resultant(A, k, W)) for k in (B, C, B + C)]
degrees = [s.Poly(f, Y, j).degree_list() for f in fs]
print("Reduced bidegrees", degrees)
assert degrees == [(8, 9), (11, 12), (12, 12)]
xs = [s.resultant(fs[0], k, Y) for k in fs[1:]]
F = (
    9216 * j**9
    - 18432 * j**8
    - 1105152 * j**7
    + 5952064 * j**6
    - 1478144 * j**5
    + 206768 * j**4
    + 155696 * j**3
    - 11524 * j**2
    - 3740 * j
    - 219
)
Q = 4 * j**2 + 28 * j + 1
target = (
    j**24
    * (2 * j - 1) ** 24
    * (2 * j + 1) ** 22
    * (2 * j + 3) ** 2
    * (4 * j - 1)
    * Q**2
    * F
)
assert s.Poly(s.gcd(*xs), j).monic() == s.Poly(target, j).monic()
print("Projection gcd verified, including all exponents.")


def fiber(f):
    return s.groebner([f, *fs], Y, j, order="lex", domain=s.QQ)


def lift_fiber(f):
    g = fiber(f)
    assert len(g) == 2 and g[1] == s.Poly(f, j).monic().as_expr()
    assert s.diff(g[0], Y) == 1

    def reduce_y(a):
        return sum(g.reduce(c)[1] * W**i for (i,), c in s.Poly(a, W).terms())

    k = s.groebner([f, *map(reduce_y, [A, B, C])], W, j, order="lex", domain=s.QQ)
    assert len(k) == 2 and k[1] == g[1] and s.diff(k[0], W) == 1
    return s.expand(Y - g[0]), s.expand(W - k[0])


for f in (4 * j - 1, 2 * j + 3):
    assert fiber(f)[0] == Y - 1
assert s.expand(fiber(2 * j - 1)[0] - Y * (Y - 3) * (Y - 1) ** 5 * (Y + 1)) == 0
for v in [-1, 3]:
    eq = s.Poly(A.subs({Y: v, j: s.Rational(1, 2)}), W)
    assert eq.monic().as_expr() == s.expand(W * (W - v))
assert lift_fiber(Q) == (-j - s.Rational(13, 2),) * 2
print("All exceptional factors excluded at y = 1, w = 0 or w = y.")

M = s.Poly(F, j, domain=s.QQ)
for prime, pattern in [(5, [9]), (7, [2, 7]), (41, [1, 8])]:
    red = s.Poly(F, j, modulus=prime)
    assert red.degree() == 9 and red.is_sqf
    assert sorted(t.degree() for t, i in red.factor_list()[1]) == pattern
print("Squarefree modular degrees at 5, 7, 41 give 9, 2+7, 1+8.")
V, U = lift_fiber(F)
K = s.QQ.alg_field_from_poly(M)


def lift(g):
    return sum((K.convert(c) * K.unit**i for (i,), c in s.Poly(g, j).terms()), K.zero)


y0, w0 = map(lift, (V, U))
j0 = K.unit
R, u = ring("z", K)
b = u - 1
r = u - y0
P = -1 - 2 * j0
e = 2 * (u - w0)
L = -j0 * u - K.convert(3) / (2 * w0)
p = (b * b - L * e).quo_ground(P)
J = j0 * (u + 2 * w0 / (P * y0))
d = (2 * J * r * b + j0 * p * e).quo_ground(P)
assert d.degree() == 2 and y0 != w0
x = K.one / d.LC
a = (J * r * b + j0 * p * e).exquo(L)
q = (b * a + J * r * e).quo_ground(P)
c = (a * p + x * u * d * e).exquo(r)
assert b * d == J * r * p + q * L
A, B, C = a * p, b * q, c * r
assert B - A == d * e and C - A == x * u * d * e
X, Y, Z = C * (A + B), B * (A + C), A * (B + C)
H = a * b * c * d
assert [k.degree() for k in [H, X, Y, Z, J]] == [8, 8, 7, 7, 1]
assert H - J * X == j0 * p * q * c * e
assert not (H - J * A * B) % r and not (H - 2 * J * A * B) % u
assert (X - Z) * (X + Z - Y) == x * u * (Y - Z) * (Y + Z - X)
assert x * H.LC * 2 * j0 == -J.LC * X.LC


def gcd(fs):
    return reduce(lambda a, b: a.gcd(b), fs).monic()


ff = [H, R.zero, J * X, J * Z, J * Y]
assert gcd(ff) == R.one
ts = [(x0 - y1) * (y1 - z) * (z - x0) for x0, y1, z in combinations(ff, 3)]
gcdp = gcd(ts)
assert len(ts) == 10 and all(ts) and max(t.degree() for t in ts) == 26
assert gcdp.degree() == 17 and gcd([gcdp, gcdp.diff(u)]) == R.one
tags = list("12345") + ["".join(i) for i in combinations("12345", 2)]
facs = dict(zip("1 35 24 34 25 45 23 12 2 15".split(), [J, a, p, b, q, c, r, d, e, u]))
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
assert word == "111002001123123"
print(word, "primitive, ten products, maximum degree 26 and squarefree gcd 17 + 1.")


def disc(f):
    v, w, z, l = [f.get((i,), K.zero) for i in [3, 2, 1, 0]]
    h = (
        w * w * z * z
        - 4 * v * z * z * z
        - 4 * w * w * w * l
        - 27 * v * v * l * l
        + 18 * v * w * z * l
        if v
        else z * z - 4 * w * l
    )
    return s.Poly.from_list(h.to_list(), j, domain=s.QQ)


bits = [v for v in tags if v in facs and facs[v].degree() >= 2]
assert bits == ["12", "24", "25", "35", "45"]
ds = [disc(facs[v]) for v in bits]
rows = []
for (lo, hi), mu in M.intervals(eps=s.Rational(1, 10**100)):
    assert mu == 1 and all(d0.count_roots(lo, hi) == 0 for d0 in ds)
    sig = [int(s.sign(d0.eval(lo))) for d0 in ds]
    mask = sum(2**i for i, v in enumerate(sig) if v < 0)
    print("Discriminant signs", sig, "mask", mask, "rho", 18 - 2 * mask.bit_count())
    rows.append(mask)
assert rows == [4, 0, 29]
print("Classes C 9, R 3, Q 0. Minimum degree 9, group S9.")
