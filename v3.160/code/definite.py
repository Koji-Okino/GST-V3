"""Classify 200002222232100, retaining the full affine quotient of F1."""

import limit
from itertools import combinations
from functools import reduce
from math import prod
from sympy.polys.rings import ring
import sympy as sp

# The last two columns are the forced order at infinity and the degree
# remaining after all split factors. Row six is the quotient K.
marks = list("12345") + ["".join(a) for a in combinations("12345", 2)]
word = "200002222232100"
weights = dict(zip(marks, map(int, word)))


def value(row, tag):
    return sum(a * (int(str(i) in tag) - int("5" in tag)) for i, a in enumerate(row, 1))


for row, wanted, inf, residual in [
    ((0, 0, 1, 0), "1 12 14 24", 0, 0),
    ((1, 1, 0, -1), "14 24 15 25", 0, 0),
    ((0, 0, 1, -1), "1 12 15 25", 1, 0),
    ((0, 0, 0, 1), "1 12 13 23", 0, 1),
    ((1, 1, -1, 0), "13 23 15 25", 0, 1),
    ((1, 0, 0, 0), "23 24 15", 1, 1),
    ((0, 1, 0, 0), "1 13 14 25", 1, 0),
    ((0, 1, 0, -1), "1 13 24 15", 0, 0),
    ((0, 1, -1, 0), "1 23 14 15", 0, 1),
]:
    vanish = {i for i in marks if weights[i] and not value(row, i)}
    assert vanish - {"34"} == set(wanted.split())
    assert int("34" in vanish) == inf
    assert 9 - sum(weights[i] for i in vanish) == residual
assert value((1, -1, 0, 0), "12") == 0
assert all(value((0, 1, -1, 0), tag) for tag in ["12", "13", "24", "25"])
print(
    "Nine residual degrees verified. F1 has 7 finite degrees plus 1 at infinity, leaving 1."
)


def identities():
    s, h, a, b, c, d, p, q, r, g, K = sp.symbols("s h a b c d p q r g K")
    m = s - h
    F1, F2, F3, F4 = K * q * r * d, a * b * c * g, a * p * c * r, s * a * p * b * q
    y1 = c * g - a * b - K * q
    y2 = r * d - a * b - (K - s * p) * q
    y3 = b * g - p * r - m * q * d
    y4 = K * r + m * a * c - (s - 1) * b * g
    z1 = c * r - a * p - (s - 1) * b * q
    z2 = d * g - a * p + b * q

    def check(u):
        assert sp.expand(u) == 0

    check((F1 + F2 - F4 - c * r * d * g) - (F2 - F4 - a * b * r * d) + r * d * y1)
    check(F2 - F4 - a * b * r * d - a * b * (y1 - y2))
    check(F2 - F3 - m * a * q * c * d - a * c * y3)
    check(
        F1
        + F2
        - F3
        - (s - 1) * b * q * d * g
        - (F2 - F3 - m * a * q * c * d)
        - q * d * y4
    )
    C = (s - 1) * b * b - K * p
    D = s * p * p - K * p - b * b
    H = K * p + b * b
    check(c * y4 - K * z1 + (s - 1) * b * y1 - a * (m * c * c - C))
    check(d * y3 - b * z2 + p * y2 + q * (m * d * d - D))
    check(g * (K * d + b * c) - a * H - K * z2 - b * y1)
    check(y4.subs(s, h) + (h - 1) * y3.subs(s, h) - r * (K - (h - 1) * p))
    # Split 12 supplies an extra congruence modulo the full quadratic.
    check(F1 - F2 - r * d * (K * q - a * b) + (F2 - F4 - a * b * r * d) + F4)
    check(
        g * (2 * K * d + b * c)
        - 2 * K * z2
        - b * y1
        - 2 * K * a * p
        + b * (K * q - a * b)
    )
    check(
        4 * K * K * D
        - b * b * C
        + b * b * (4 * K * K + (s - 1) * b * b)
        - p * (4 * K * K * (s * p - K) + K * b * b)
    )
    check(g * (p * c - b * d) - q * H - p * y1 + b * z2)
    check(
        p * (K * d + b * c)
        + (s - 1) * b * (p * c - b * d)
        - c * (s * p * b - m * c * d)
        - d * (m * c * c - C)
    )


identities()
print(
    "General K, evaluation at h, full split-12 congruences and reconstruction identities verified."
)
x, z, Y, S, T, t = sp.symbols("x z Y S T t")
e = z**2 - 1
H = z**2 - S * z + T
A = 2 * (Y + 1) * (S + T + 1)
b1 = S * Y + 2 * S + T + 2 * Y + 3
B = 1 + b1 * x + A * x**2
C = S + Y + 2 + (b1 + A / 2) * x + A * x**2
P = 1 + (2 * T + 2 - S**2) * x + ((T + 1) ** 2 - S**2) * x**2
K = 1 + (1 - Y**2) * x
phi = (z - 1) ** 2 * (z - Y) * H
assert sp.cancel(e**2 * (z * B - C).subs(x, 1 / e) - phi) == 0
assert sp.cancel(H * H.subs(z, -z) - e**2 * P.subs(x, 1 / e)) == 0
assert sp.expand((x + 1) * B**2 - x * C**2 - K * P) == 0
hatB = e**2 + b1 * e + A
assert sp.rem(hatB - S * (z + 1) ** 2 * (z + Y), H, z) == 0
E = 4 * (z - 1) ** 3 * (z - Y) ** 2 + t * S**2 * z**2 * (z + 1)
assert (
    sp.rem(
        4 * e**3 * (z**2 - Y**2) ** 2
        + t * z**2 * hatB**2
        - (z + 1) ** 3 * (z + Y) ** 2 * E,
        H,
        z,
    )
    == 0
)
M = 2 * (T + Y**2) * (S - T - 1) * (S + T + 1) / (S * T)
N = 2 * (S**2 * T - T**2 - T * Y**2 - T - Y**2) / (S * T)
D = -P + M * x + N
assert sp.rem(sp.cancel(S * T * (z * (M + N * e) - 2 * e * (z**2 - Y**2))), H, z) == 0
print("Quintic parametrization and the two residues checked.")

E0, E1 = reversed(sp.Poly(sp.rem(E, H, z), z).all_coeffs())
W = sp.expand(S * E0 + T * E1)
assert W.coeff(t) == -(S**2) * T**2 and sp.degree(W, t) == 1
f = sp.expand((x + 1 + t) * P**2 - x * D**2 - K * P - t * B**2)
assert f.coeff(x, 0) == 0 and sp.degree(f, x) == 4
U = sp.cancel((S * T) ** 2 * f.coeff(x, 1))
V = sp.cancel(S * T * f.coeff(x, 4) / (S + T + 1) ** 2)
assert sp.denom(U) == sp.denom(V) == 1


def strip(poly, factors, variables):
    for a, n in factors:
        poly = sp.cancel(poly / a**n)
        assert sp.denom(poly) == 1
    return sp.Poly(poly, *variables, domain=sp.ZZ).primitive()[1].as_expr()


eq = [
    strip(sp.resultant(W, p, t), [(S, i), (T, j)], (Y, S, T))
    for p, (i, j) in zip([E0, U, V], [(2, 1), (2, 2), (1, 1)], strict=True)
]
assert [sp.Poly(p, Y, S, T).total_degree() for p in eq] == [4, 6, 6]
pairs = [
    strip(sp.resultant(a, b, Y), [(T, 4), (S, i), (S - T - 1, j)], (S, T))
    for (a, b), (i, j) in zip(
        combinations(eq, 2), [(0, 2), (1, 4), (0, 2)], strict=True
    )
]
assert [sp.Poly(p, S, T).total_degree() for p in pairs] == [14, 11, 26]
final = [sp.resultant(pairs[0], p, S) for p in pairs[1:]]
g = sp.Poly(sp.gcd(*final), T, domain=sp.QQ).monic()
Q1 = 31 * T - 21
Q2 = 47 * T**2 - 110 * T + 104
Q5 = 288 * T**5 + 1152 * T**4 + 3557 * T**3 - 1045 * T**2 + 3527 * T - 63
target = (
    T**28
    * (T - 3) ** 2
    * (T - 2)
    * (T - 1) ** 30
    * (T + 1) ** 29
    * (3 * T + 2)
    * Q1
    * Q2**2
    * Q5
)
assert g == sp.Poly(target, T, domain=sp.QQ).monic()
print(
    "Degrees after t, Y and S:",
    [4, 6, 6],
    [14, 11, 26],
    list(map(lambda p: sp.degree(p, T), final)),
)
for r, expected in [
    (3, S),
    (2, S + 3),
    (1, (S - 2) ** 3),
    (-1, S**3),
    (-sp.Rational(2, 3), 3 * S + 1),
]:
    h = sp.Poly(sp.gcd_list([p.subs(T, r) for p in pairs]), S, domain=sp.QQ).monic()
    assert h == sp.Poly(expected, S, domain=sp.QQ).monic()
    assert (
        sp.rem(
            S**3 * (S - T - 1) ** 3 * (S + T + 1) ** 3, expected.subs(T, r), S
        ).subs(T, r)
        == 0
    )
print("Five exceptional values excluded.")

fields = [
    (Q1, sp.Rational(48, 31), -sp.Rational(21, 31), -sp.Rational(5, 36)),
    (Q2, (T + 4) / 2, -T / 2, -sp.Rational(1, 3)),
    (
        Q5,
        -(
            17546400 * T**4
            + 58312800 * T**3
            + 157463777 * T**2
            - 312335726 * T
            + 65225665
        )
        / 91336717,
        (
            74045376 * T**4
            + 278460576 * T**3
            + 785458006 * T**2
            - 397514389 * T
            - 50690577
        )
        / 548020302,
        (
            1501525327392 * T**4
            + 5999589684576 * T**3
            + 18456015097805 * T**2
            - 5789894025778 * T
            + 17628715985249
        )
        / 236744770464,
    ),
]
for q, s0, y0, t0 in fields:
    qpoly = sp.Poly(q, T, domain=sp.QQ)
    assert qpoly.is_irreducible
    base = sp.groebner([*pairs, q], S, T, domain=sp.QQ, order="lex")
    assert list(base) == [S - s0, qpoly.monic().as_expr()]
    full = sp.groebner([*eq, *base], Y, S, T, domain=sp.QQ, order="lex")
    assert list(full) == [Y - y0, S - s0, qpoly.monic().as_expr()]
    assert sp.gcd(T * s0 * (s0 - T - 1) * (s0 + T + 1) * t0, q, T) == 1
    assert full.reduce(sp.expand(W.subs(t, t0)))[1] == 0
    for p in [E0, E1] + [sp.cancel((S * T) ** 2 * f.coeff(x, j)) for j in range(1, 5)]:
        assert full.reduce(sp.expand(p.subs(t, t0)))[1] == 0
    n = qpoly.count_roots(-sp.oo, sp.oo)
    assert n == (0 if q == Q2 else 1)
    if n:
        if q == Q5:
            lo, hi = sp.S.Zero, sp.Rational(1, 50)
            assert qpoly.count_roots(lo, hi) == 1
            assert sp.Poly(y0, T).count_roots(lo, hi) == 0 and y0.subs(T, lo) < 0
        else:
            assert y0 < 0
    print(
        "Field degree",
        qpoly.degree(),
        "real embeddings",
        n,
        "all coefficients checked.",
    )


def gcd(*polys):
    return reduce(lambda a, b: a.gcd(b), polys).monic()


def reconstruct(data, expected):
    factor, s0, y0, t0 = data
    F = sp.Poly(factor, T, domain=sp.QQ)
    field = sp.QQ.alg_field_from_poly(F) if F.degree() > 1 else sp.QQ
    n = field.unit if F.degree() > 1 else field(21, 31)

    def ev(poly):
        return sum(
            (field.convert(c) * n**i for (i,), c in sp.Poly(poly, T).terms()),
            field.zero,
        )

    u, y, tv = map(ev, [s0, y0, t0])
    R, X = ring("x", field)

    def lift(poly):
        return sum(
            (ev(c) * X**i for (i,), c in sp.Poly(poly.subs({Y: y0, S: s0}), x).terms()),
            R.zero,
        )

    b, c, p, K0 = lift(B) * tv, lift(C) * tv, lift(P) * tv, lift(K)
    m0 = 2 * (n + y * y) * (u - n - 1) * (u + n + 1) / (u * n)
    n0 = 2 * (u * u * n - n * n - n * y * y - n - y * y) / (u * n)
    d = -p + (m0 * X + n0) * tv
    s = (X + 1 + tv) * (field.one / tv)
    mu = X * (field.one / tv)
    assert mu * c * c == (s - 1) * b * b - K0 * p
    assert mu * d * d == s * p * p - K0 * p - b * b
    assert not (2 * K0 * d + b * c) % p
    H0 = K0 * p + b * b
    G = gcd(H0, K0 * d + b * c)
    assert G.degree() == expected
    print("Field degree", F.degree(), "gcd degree", G.degree())
    if expected != 2:
        return
    assert F.degree() == 5 and sp.degree(t0, T) == 4 and K0.degree() == 1
    g = H0.exquo(G)
    a = (K0 * d + b * c).exquo(G)
    q = (p * c - b * d).exquo(G)
    r = (s * p * b - mu * c * d).exquo(G)
    facs = dict(
        zip("1 12 13 14 15 23 24 25".split(), [a, p, b, c, d, q, r, g], strict=True)
    )
    assert all(f.degree() == weights[k] for k, f in facs.items())
    f1, f2, f3, f4 = K0 * q * r * d, a * b * c * g, a * p * c * r, s * a * p * b * q
    assert f2 - f3 == mu * a * q * c * d and f2 - f4 == a * b * r * d
    assert f1 + f2 - f4 == c * r * d * g and f3 - f4 == a * p * d * g
    assert f4 * (f1 + f2 - f4) == s * (f4 * (f1 + f2 - f4) - f3 * (f1 + f2 - f3))
    forms = [f1, f2, f3, f4, R.zero]
    assert [f.degree() for f in forms[:4]] == [8, 8, 9, 9]
    assert gcd(*forms) == R.one
    products = [(i - j) * (j - k) * (k - i) for i, j, k in combinations(forms, 3)]
    assert len(products) == 10 and all(products)
    assert max(i.degree() for i in products) == 26
    common = gcd(*products)
    assert common.degree() == 17 and gcd(common, common.diff(X)) == R.one
    assert prod(facs.values()).monic() == common
    for tag in marks:
        ds = [
            forms[i] - forms[j]
            for i, j in combinations(range(5), 2)
            if (str(i + 1) in tag) == (str(j + 1) in tag)
        ]
        finite = gcd(*ds)
        inf = min(9 - v.degree() for v in ds)
        assert finite == facs.get(tag, R.one).monic()
        assert inf == int(tag == "34") and finite.degree() + inf == weights[tag]
    print(
        word, "primitive, F1 degree 8, ten products, maximum 26, squarefree gcd 17 + 1."
    )

    def disc(f):
        v, w, z, l = [f.get((i,), field.zero) for i in (3, 2, 1, 0)]
        value = (
            w * w * z * z
            - 4 * v * z * z * z
            - 4 * w * w * w * l
            - 27 * v * v * l * l
            + 18 * v * w * z * l
            if v
            else z * z - 4 * w * l
        )
        return sp.Poly.from_list(value.to_list(), T, domain=sp.QQ)

    ds = [disc(facs[k]) for k in marks if weights[k] >= 2]
    [((lo, hi), mult)] = F.intervals(eps=sp.Rational(1, 10**60))
    assert mult == 1 and all(f.count_roots(lo, hi) == 0 for f in ds)
    signs = [int(sp.sign(f.eval(lo))) for f in ds]
    mask = sum(2**i for i, v in enumerate(signs) if v < 0)
    assert signs == [1, 1, -1, 1, 1, 1, 1, -1] and mask == 132
    print("Discriminant signs", signs, "mask", mask, "rho", 18 - 2 * mask.bit_count())


for data, expected in zip(fields, [1, 4, 2], strict=True):
    reconstruct(data, expected)
for prime, pattern in [(23, [5]), (7, [1, 4]), (17, [2, 3])]:
    fp = sp.Poly(Q5, T, modulus=prime)
    assert fp.degree() == 5 and fp.is_sqf
    assert sorted(q.degree() for q, n in fp.factor_list()[1]) == pattern


def squareclass(expr):
    d = sp.discriminant(expr, T)
    return sp.sign(d) * prod(p for p, k in sp.factorint(abs(d)).items() if k % 2)


assert squareclass(Q5) == 4126
assert (
    squareclass(T**6 - 20 * T**5 + 76 * T**4 - 158 * T**3 - 253 * T**2 + 120 * T - 16)
    == 21295
)
print(
    "Classes C 5, R 1, Q 0. Minimum degree 5, group S5. Square classes 4126 and 21295."
)
