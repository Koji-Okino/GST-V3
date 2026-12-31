"""Check the octic 210001121011323 independently in the unscaled shifted coordinate.

Use u = v - y, where y is v at split 15 and z = y - v(split 12).
Throughout this script k is the unscaled parameter. The parameter in the
scaled presentation is k/z, with x = p/z and w = y/z.
"""

import limit
from functools import reduce
from itertools import combinations
import sympy as S
from sympy.polys.rings import ring

u, p, z, k, y = S.symbols("u p z k y")
M = S.Poly.from_list(
    [
        10497600,
        -278629632,
        3079945296,
        -18028349568,
        59222103580,
        -95675703616,
        -25125416393,
        473255512484,
        -1034587373677,
        934010482416,
        406766401012,
        -2252485453296,
        3010722343056,
        -2213526057984,
        957964216320,
        -228535271424,
        23219011584,
    ],
    z,
    domain=S.ZZ,
)
m_coeff = [
    144,
    -2640,
    20560,
    -88208,
    220946,
    -290818,
    31855,
    555158,
    -897038,
    488470,
    269415,
    -597654,
    439711,
    -248076,
    163350,
    -83592,
    18225,
]
for name, f in [
    ("M(z)", M),
    ("m(x)", S.Poly.from_list(m_coeff, S.Symbol("x"), domain=S.ZZ)),
]:
    assert f.primitive()[0] == 1
    for prime, degrees in [(347, [16]), (163, [1, 15]), (73, [2, 3, 11])]:
        assert f.LC() % prime
        red = f.set_modulus(prime)
        assert (
            red.is_sqf
            and sorted(t.degree() for t, n in red.factor_list()[1]) == degrees
        )
        print(name, "modulo", prime, "degrees", degrees)

# Eliminate p using the unscaled formulas, including their exceptional branch.
P, d, F, Q = u + p, u + z, u + y, u
J, N = u + p + z - 3 * k, -3 * u - z * p / k
W, R = J * Q, d**2 - k * P
a, c = -(W * d + P * R) / 4, -(d * N + P**2) / 4
A, C = a * P, c * R
L = d * P**2 + (2 * k * P - d**2) * N
assert S.expand(4 * (C - A) - d * L) == 0
assert (
    S.expand(
        4 * k * F * A
        + k * d * L
        - P * R * (d**2 - k * F * P)
        - W * d * ((2 - F) * k * P - d**2)
    )
    == 0
)
T = S.div(L, F, u)[0] / 4
e, g = L.subs(u, -y), (2 * A + d * T).subs(u, -y)
Y = z * z / (k * p)
K = z * (p - 2 * z) / (p**2 - 3 * z)
special = {p: S.Rational(3, 2), z: S.Rational(3, 4)}
s1, s2 = [S.cancel(f.subs(y, Y).subs(special)) for f in (e, g)]
assert S.expand(512 * k**3 * s1 - 27 * (2 * k - 1) * (4 * k - 1) ** 2) == 0
assert (
    S.expand(4096 * k**4 * s2 + 27 * (16 * k**4 - 88 * k**3 + 72 * k**2 - 24 * k + 3))
    == 0
)
assert S.Poly(S.gcd(s1.as_numer_denom()[0], s2.as_numer_denom()[0]), k).degree() == 0
print("Exceptional denominator: coprime numerators.")


def clear(f, den):
    h = S.cancel(den * f.subs(y, Y).subs(k, K))
    return S.Poly(h, p, z, domain=S.ZZ).as_expr()


e0, g0 = clear(e, p**3 * (2 * z - p) ** 3), clear(g, 4 * p**4 * (2 * z - p) ** 4)
assert [S.degree(f, p) for f in (e0, g0)] == [8, 10]
assert S.LC(e0, p) == S.LC(g0, p) == 2 * z
res = S.resultant(e0, g0, p)
assert (
    S.expand(res + 6530347008 * z**66 * (2 * z - 3) * (4 * z - 3) ** 12 * M.as_expr())
    == 0
)
print(
    "Unscaled resultant verified. Degrees in p: 8, 10. Degree in z of resultant:",
    S.degree(res, z),
)
for r, t in [(S.Rational(3, 2), 1), (S.Rational(3, 4), 4)]:
    gcd = S.Poly(S.gcd(e0.subs(z, r), g0.subs(z, r)), p).monic()
    assert gcd.as_expr() == S.expand((p - S.Rational(3, 2)) ** t)
print("Rational exceptions: monic gcds (p-3/2) and (p-3/2)^4.")

field = S.QQ.alg_field_from_poly(M, alias="a")
generator = field.unit


def specialize(f):
    r = S.Poly(0, p, domain=field)
    for (i, j), coeff in S.Poly(f, p, z, domain=S.QQ).terms():
        r += S.Poly.from_dict(
            {(i,): generator**j * field.convert(coeff)}, p, domain=field
        )
    return r


G = specialize(e0).gcd(specialize(g0))
assert G.degree() == 1 and G.rep.to_list()[0] == field.one
p, z = -G.rep.to_list()[-1], generator
assert p * z * (p**2 - 3 * z) * (p - 2 * z) != field.zero
k = z * (p - 2 * z) / (p**2 - 3 * z)
y = z * z / (k * p)
print("Linear gcd in the degree-16 field. All scalar denominators nonzero.")
x, w = p / z, y / z
assert k / z == (x / w - x + 2) / 3 and k * x * w == field.one
assert reduce(lambda s, b: s * x + b, m_coeff, field.zero) == field.zero
assert (
    reduce(
        lambda s, b: s * w + b,
        [
            6144,
            -73728,
            444160,
            -1751424,
            4972496,
            -10681168,
            17900740,
            -23846144,
            25502791,
            -21973768,
            15211088,
            -8369568,
            3580342,
            -1145304,
            255636,
            -34992,
            2187,
        ],
        field.zero,
    )
    == field.zero
)
print("Scaled x = p/z and w = y/z satisfy their degree-16 equations.")

U, u = ring("u", field)
P, d, F, Q = u + p, u + z, u + y, u
J, N = u + p + z - 3 * k, -3 * u - z * p / k
W, R = J * Q, d**2 - k * P
a, c = -(W * d + P * R) / 4, -(d * N + P**2) / 4
A, C = a * P, c * R
T = (d * P**2 + (2 * k * P - d**2) * N).exquo(4 * F)
D = d * T
B = A + D
b = B.exquo(Q)
assert not (2 * A + D) % F and C == A + D * F
X, Y, Z = C * (A + B), B * (A + C), A * (B + C)
H = -4 * a * b * c * d
assert H - J * Y == b * P * R * T * F
q1, q2 = (X - Z) * (X + Z - Y), (Y - Z) * (Y + Z - X)
assert q1 == F * q2 and q2 == 2 * A * B * C * D
forms = [U.zero, H, J * Z, J * X, J * Y]
splits = {
    "1": T,
    "2": J,
    "12": d,
    "13": P,
    "14": R,
    "15": Q,
    "25": F,
    "34": b,
    "35": c,
    "45": a,
}
labels = list("12345") + ["".join(b) for b in combinations("12345", 2)]
profile = "".join(
    "1" if i == "24" else str(splits.get(i, U.one).degree()) for i in labels
)
assert profile == "210001121011323"
prod = U.one
for label, f in splits.items():
    for i, j in combinations(range(5), 2):
        if (str(i + 1) in label) == (str(j + 1) in label):
            assert not (forms[i] - forms[j]) % f
    prod *= f
assert prod.degree() == 17
assert [i + 1 for i, f in enumerate(forms) if f.degree() == 9] == [2, 4]
assert H.LC == forms[3].LC
trips = [(f - g) * (g - h) * (h - f) for f, g, h in combinations(forms, 3)]
assert len(trips) == 10 and all(trips) and max(t.degree() for t in trips) == 26


def gcd_all(ff):
    return reduce(lambda a, b: a.gcd(b), ff).monic()


assert gcd_all(forms) == U.one
assert gcd_all(trips) == prod.monic()
assert gcd_all([prod, prod.diff(u)]) == U.one
print("Profile", profile, "verified. Inverse pencil, primitive tuple, ten products,")
print("squarefree gcd of affine degree 17, order one at infinity on split 24.")


def bounds(coeff, left, right):
    # All isolating intervals are positive. Bound each Horner step over Q.
    lo = hi = S.Rational(0)
    for t in coeff.to_list():
        h = S.QQ.to_sympy(t)
        lo, hi = min(lo * left, lo * right) + h, max(hi * left, hi * right) + h
    return lo, hi


def sign(coeff, left, right):
    lo, hi = bounds(coeff, left, right)
    assert lo * hi > 0
    return 1 if lo > 0 else -1


discs = [r.discriminant() for r in [a, b, c, R, T]]
assert all(disc != field.zero for disc in discs)
intervals = M.intervals(eps=S.Rational(1, 10**40))
assert len(intervals) == 4
print("Discriminant order: a, b, c, R, T.")
for ((l, r), n), i, mask in zip(intervals, [74, 78, 228, 360], [4, 0, 4, 19]):
    assert n == 1 and i < 100 * l < 100 * r < i + 1
    signs = [sign(disc, l, r) for disc in discs]
    assert sum(bit for bit, s in zip([16, 4, 8, 2, 1], signs) if s < 0) == mask
    xl, xh = bounds(x, l, r)
    j = int(100 * xl)
    assert j < 100 * xl < 100 * xh < j + 1
    print(
        i,
        "< 100 z <",
        i + 1,
        "and",
        j,
        "< 100 x <",
        j + 1,
        signs,
        "mask",
        mask,
        "rho",
        18 - 2 * mask.bit_count(),
    )
