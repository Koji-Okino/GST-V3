"""Eliminate and reconstruct profile 110000031232212 over a pure cubic field."""

import limit
from functools import reduce
from itertools import combinations

import sympy as S
from sympy.polys.rings import ring

t, s, u, j, w, m, y = S.symbols("t s u j w m y")
c = t - u
L = -j * t**2 + (s + 1) * u * t - u**2
lam = 1 + 3 * m / 2
W = j * t + lam - j - w
G = j * m * t**2 + L * W
q = S.cancel(((t - 1) * L - c**2) / (j * t))
expr = L * (lam * t - w) + (j * t - w) * c**2 + 3 * j * m * t**3 / 2
assert S.cancel(expr - t * (G + j * m * t**2 / 2 - j * q * (j * t - w))) == 0
f = -u * (lam - j) + (1 - s) * w
g = (s + 1) * u * lam + (j - 1) * w - 2 * j * u
assert S.expand(expr - u * t * f - t**2 * g) == 0
mat, rhs = S.linear_eq_to_matrix([f, g], [m, w])
det = S.factor(mat.det())
assert S.cancel(det + 3 * u * (j - s**2) / 2) == 0
adj = mat.adjugate() * rhs
m0 = 2 * (j - s) ** 2 / (3 * (j - s**2))
w0 = j * u * (1 - s) / (j - s**2)
for a, b in zip(adj, [m0, w0]):
    assert S.cancel(a - det * b) == 0

d = 3 * u - 2
b0 = s + 3 * u - 3
N = 3 * s**2 * u - 3 * s**2 - 3 * s * u + 4 * s + 3 * u - 3
G1 = G.subs({m: m0, w: w0})
assert (
    S.cancel(G1.subs(t, u) - j * u**2 * (s - j) * (d * j - N) / (3 * (j - s**2))) == 0
)
assert S.expand(N.subs(u, S.Rational(2, 3)) + (s - 1) ** 2) == 0
assert S.cancel(N / d - s**2 + (s - 1) * b0 / d) == 0
assert S.cancel(N / d - s - 3 * (s - 1) ** 2 * (u - 1) / d) == 0
B0 = u * (s - 1) * (u - 1) * d * b0 * N


def specialize(F):
    return S.factor(F.subs({m: m0, w: w0}).subs(j, N / d))


L0, M, W0, G0, q0 = map(specialize, [L, m, W, G, q])


def integral(F):
    return S.Poly(S.cancel(F), t, s, u, domain=S.ZZ).as_expr()


P = integral(d**2 * b0 * G0 / c)
K = integral(d * (c**2 - t * L0))
R = integral(d**2 * b0 * S.diff(S.cancel(c * (q0 * W0 - M * t) + t * q0 * G0 / c), t))
assert [S.Poly(F, t, s, u).degree_list() for F in [P, K, R]] == [
    (2, 5, 5),
    (3, 2, 3),
    (4, 5, 7),
]


def project(T):
    h = S.Poly(S.resultant(P, T, t), s, u, domain=S.QQ)
    assert h
    forbidden = S.Poly(B0, s, u, domain=S.QQ)
    while True:
        divisor = h.gcd(forbidden)
        if divisor.total_degree() == 0:
            return h.as_expr()
        h = h.exquo(divisor)


H1, H2, H3 = map(project, (K, R, K + R))
deg = [S.Poly(F, s, u).degree_list() for F in (H1, H2, H3)]
assert deg == [(3, 6), (7, 12), (9, 13)]
print("Stripped resultant bidegrees", deg)


def pair(h):
    return S.Poly(S.resultant(H1, h, s), u, domain=S.QQ)


end = pair(H2).gcd(pair(H3))
goal = S.Poly(u**5 * (u - 1) ** 15 * d**10 * (d**3 - 2), u, domain=S.QQ)
assert end.monic() == goal.monic()
print("Projection gcd proportional to u^5 (u-1)^15 (3u-2)^10 ((3u-2)^3-2)")

poly = S.Poly(y**3 - 2, y, domain=S.QQ)
assert poly.is_irreducible and poly.discriminant() == -108
assert poly.count_roots(-S.oo, S.oo) == 1
field = S.QQ.alg_field_from_poly(poly)
eta = field.unit
root = (eta + 2) / 3
sigma = -(1 + eta) / 3
TR, x = ring("t", field)
SR, z = ring("s", field)


def gcd(seq):
    return reduce(lambda a, b: a.gcd(b), seq).monic()


def fiber(F):
    return sum(
        (z**h) * (field.convert(a) * root**i) for (i, h), a in S.Poly(F, u, s).terms()
    )


assert gcd([fiber(H1), fiber(H2)]) == z - sigma
assert not fiber(H3).evaluate(z, sigma)


def evaluate(F):
    a, b = S.cancel(F).as_numer_denom()
    assert not b.has(t)
    denom = sum(
        field.convert(v) * root**i * sigma**h for (i, h), v in S.Poly(b, u, s).terms()
    )
    assert denom
    return sum(
        (x**k) * (field.convert(v) * root**i * sigma**h / denom)
        for (i, h, k), v in S.Poly(a, u, s, t).terms()
    )


assert evaluate(B0)
P, K, R = map(evaluate, (P, K, R))
common = gcd([P, K, R])
assert common == x - 2 - eta - eta**2
print("Specializations s=-(1+eta)/3, root of U = 2+eta+eta^2, eta^3=2")

j, m, W, G, L, q, c = map(evaluate, (N / d, M, W0, G0, L0, q0, c))
U = -j * common
J = G.exquo(c * U)
a = (q * W - m * x).exquo(U)
p = (c * c - x * L).exquo(U)
r = (c * a + x * J * q).exquo(U)
b = (-j * x * r - (x - 1) * J * p).exquo(c)
A, B, C = a * p, b * q, c * r
D = B - A
assert C - A == x * D and not (A + B) % x
assert c * D == J * p * q + r * L and p * W == -j * x * a - J * c
H = a * b * c * D
X, Y, Z = C * (A + B), B * (A + C), A * (B + C)
assert H - J * Y == m * x * p * b * r
assert (X - Z) * (X + Z - Y) == x * (Y - Z) * (Y + Z - X)
F = [H, J * X, J * Z, TR.zero, J * Y]
assert gcd(F) == TR.one and max(h.degree() for h in F) == 9
products = [(i - jj) * (i - k) * (jj - k) for i, jj, k in combinations(F, 3)]
assert len(products) == 10 and all(products)
assert max(h.degree() for h in products) == 26
D0 = gcd(products)
assert D0.degree() == 17 and D0.gcd(D0.diff(x)) == TR.one
assert D0 == (J * A * B * C * D * x).monic()
labels = list("12345") + ["".join(p) for p in combinations("12345", 2)]
factors = dict(
    zip("1 25 34 23 45 35 24 14 2 15".split(), [J, a, p, b, q, c, r, D, TR.one, x])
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
assert word == "110000031232212"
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
    # In the real embedding eta is positive and all nonzero coefficients agree in sign.
    signs = {1 if k > 0 else -1 for k in h.to_list() if k}
    assert len(signs) == 1
    return signs.pop()


tests = [tag for tag in labels if tag in factors and factors[tag].degree() >= 2]
assert tests == "14 23 24 25 34 45".split()
signs = [disc_sign(factors[tag]) for tag in tests]
assert signs == [1, 1, 1, 1, -1, 1]
mask = sum(1 << i for i, v in enumerate(signs) if v < 0)
assert mask == 16
print("Signs", signs, "mask", mask, "rho", 18 - 2 * mask.bit_count())
print("Classes C 3, R 1, Q 0. Degree 3, discriminant -108, group S3.")
