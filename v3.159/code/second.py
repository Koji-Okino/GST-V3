"""Exact classification of profile 110000013122223."""

import limit
from functools import reduce
from itertools import combinations
import sympy as S
from sympy.polys.rings import ring

t, j, u, z, h, l, v = S.symbols("t j u z h l v")
P = -(1 + j)
R = j * (z - t)
J = j * t + h
L = -j * t * t + l * t + 3 * u**2
b = t - u
r = S.cancel(((j - 1) * t * R + 2 * P * (t - 1) * J) / (-j * (3 * j + 1)))
f = R * r - b * b - (t - 1) * L
h0 = S.solve(f.subs(t, 0), h)[0]
assert not S.cancel(h0 + (3 * j + 1) * u * u / (P * z))
assert S.cancel(S.diff(f.subs(t, 0), h))
l0 = S.solve(S.Poly(f.subs(h, h0), t).nth(2), l)[0]
assert not S.cancel(
    l0
    - (4 * j**2 * z**2 - j**2 * z - 6 * j * u**2 - 2 * j * z - 2 * u**2 - z)
    / (z * (3 * j + 1))
)


def sub(hh):
    return S.cancel(hh.subs({l: l0, h: h0}))


r, L, J, f = map(sub, [r, L, J, f])
p = S.cancel((b * b - L) / P)
q = S.cancel(((j - 1) * t * p + 2 * J * r) / P)
assert S.Poly(f, t).degree() == 1 and not S.cancel(f.subs(t, 0))
g = (P * (t - 1) * J - (j - 1) * t * R).subs(t, u)
k = S.Poly(J * p * r + q * L, t).nth(4) - 2
B0 = j * (j - 1) * (j + 1) * (3 * j + 1) * u * z * (u - 1)


def num(F):
    a, b = S.cancel(F).as_numer_denom()
    assert not S.cancel(B0**4 / b).as_numer_denom()[1].free_symbols
    return a


equations = [num(S.diff(f, t)), num(g / u), num(k), v * B0 - 1]
basis = S.groebner(equations, v, z, u, j, domain=S.QQ, order="lex")
poly = S.Poly(3 * j**3 - j**2 + j + 1, j, domain=S.QQ)
expected = [
    16 * v + 4263 * j**2 - 3422 * j + 3027,
    z - 3 * j**2 + j + 1,
    u + 3 * j**2 - j - 1,
    poly.as_expr(),
]
assert len(basis) == 4 and all(
    S.expand(a - S.Poly(b, v, z, u, j, domain=S.QQ).monic().as_expr()) == 0
    for a, b in zip(basis, expected)
)
print("Lex basis, up to constants", expected)
assert (
    poly.is_irreducible
    and poly.discriminant() == -304
    and poly.count_roots(-S.oo, S.oo) == 1
)
field = S.QQ.alg_field_from_poly(poly)
TR, x = ring("t", field)


def gcd(seq):
    return reduce(lambda a, b: a.gcd(b), seq).monic()


def ev(F):
    a0, b0 = S.cancel(
        F.subs({u: 1 + j - 3 * j**2, z: 3 * j**2 - j - 1})
    ).as_numer_denom()
    rem = S.rem(a0 * S.invert(b0, poly.as_expr(), j), poly.as_expr(), j)
    return sum(
        (x**k) * (field.convert(w) * field.unit**i)
        for (i, k), w in S.Poly(rem, j, t).terms()
    )


assert ev(B0)
P, R, J, b, p, q, r, L = map(ev, [P, R, J, b, p, q, r, L])
a = (P * q - J * r).exquo(b)
c = (R * q + (x - 1) * J * p).exquo(b)
A, B, C = a * p, b * q, c * r
D = B - A
assert D.degree() == 3 and D.LC == field.convert(2)
assert C - A == x * D and not (A + B) % x
assert b * D == J * p * r + q * L
H = a * b * c * D
X, Y, Z = C * (A + B), B * (A + C), A * (B + C)

assert (X - Z) * (X + Z - Y) == x * (Y - Z) * (Y + Z - X)
F = [H, J * X, J * Z, J * Y, TR.zero]
assert gcd(F) == TR.one and max(h.degree() for h in F) == 9
products = [(i - jj) * (i - k) * (jj - k) for i, jj, k in combinations(F, 3)]
assert len(products) == 10 and all(products)
assert max(h.degree() for h in products) == 26
D0 = gcd(products)
assert D0.degree() == 17 and D0.gcd(D0.diff(x)) == TR.one
assert D0 == (J * A * B * C * D * x).monic()
labels = list("12345") + ["".join(p) for p in combinations("12345", 2)]
factors = dict(
    zip("1 24 35 23 45 34 25 15 2 14".split(), [J, a, p, b, q, c, r, D, TR.one, x])
)
word = ""
for label in labels:
    within = [
        F[i] - F[k]
        for i, k in combinations(range(5), 2)
        if (str(i + 1) in label) == (str(k + 1) in label)
    ]
    finite = gcd(within)
    infinity = min(9 - h.degree() for h in within)
    assert finite == factors.get(label, TR.one).monic() and infinity == int(
        label == "2"
    )
    word += str(finite.degree() + infinity)
assert word == "110000013122223"
print(word, "primitive, ten products, maximum degree 26, squarefree gcd 17 + 1")


def disc_sign(f):
    v, w, a, b = (f.get((i,), field.zero) for i in (3, 2, 1, 0))
    if f.degree() == 3:
        h = (
            w * w * a * a
            - 4 * v * a**3
            - 4 * w**3 * b
            - 27 * v * v * b * b
            + 18 * v * w * a * b
        )
    else:
        assert f.degree() == 2
        h = a * a - 4 * w * b
    dd = S.Poly.from_list(h.to_list(), j, domain=S.QQ)
    assert dd.count_roots(lo, hi) == 0
    return S.sign(dd.eval(lo))


lo, hi = S.Rational(-469396425, 10**9), S.Rational(-469396424, 10**9)
assert poly.count_roots(lo, hi) == 1
tests = [tag for tag in labels if tag in factors and factors[tag].degree() >= 2]
assert tests == "15 24 25 34 35 45".split()
signs = [disc_sign(factors[tag]) for tag in tests]
assert signs == [-1, 1, 1, 1, 1, 1]
mask = sum(1 << i for i, v in enumerate(signs) if v < 0)
assert mask == 1
print("Signs", signs, "mask", mask, "rho", 18 - 2 * mask.bit_count())
print("Classes C 3, R 1, Q 0. Degree 3, discriminant -304, group S3.")
