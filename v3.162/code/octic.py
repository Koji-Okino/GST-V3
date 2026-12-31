"""A quadratic product and the octic for profile 211001122001223."""

import limit
from functools import reduce
from itertools import combinations
from math import prod
from pathlib import Path

import flint as f
import sympy as sy
from sympy.polys.rings import ring

word = "211001122001223"
tags = list("12345") + ["".join(i) for i in combinations("12345", 2)]
weights = dict(zip(tags, map(int, word), strict=True))
for label, same, extra in [
    ("1", "35 34 45 12 3", 0),
    ("3", "14 15 45 1", 0),
    ("5", "14 34 13 1 25 3", 0),
    ("4", "35 15 13 1 3", 1),
]:
    assert {z for z in tags if weights[z] and (label in z) == ("2" in z)} == set(
        same.split()
    )
    assert sum(weights[z] for z in same.split()) == 9 - extra
print("Forced degrees for H and the three differences: 9, 9, 9, 8.")

C = f.fmpq_mpoly_ctx.get(("t", "x", "m", "k"))
t, x, m, k = C.gens()
a = (t - x) * (t - k * x)
plus = (t - k * x) ** 2 * (k**2 * (m + 1) * t + m - 1)
minus = (t - x) ** 2 * k**2 * (m - 1) * (t - 1)
# Variables b,c,N,L,r,D store k^2*m*b, k^2*c, k^2*N, k^4*L, 2*m*r, 2*k^2*D.
b = (plus + minus) / (2 * t)
c = (plus - minus) / 2
N = (m - 1) * (k**2 * (m + 1) * t + m - 1)
L = k * k * a**2 * N - t * b**2
assert c**2 == t * b**2 - (t - 1) * L
r = 2 * m * (t - k * x) + (k * x - x) * (k * x - 1)
D = (2 * c + k**2 * (m - 1) * (t - x) * r) / (t - k * x)
assert D.degrees()[0] == 2 and L.degrees()[0] == 5
zero = (r * c**2 + D * a * b).subs({"t": 0})
R = r * L.derivative("t") - 3 * D.derivative("t") * a * b


def lc(g):
    h = g.degrees()[0]
    return C.from_dict({(0, *p[1:]): v for p, v in g.terms() if p[0] == h})


def prem(u, h):
    # Pseudo-remainder in t. lc(D) is a unit at every allowed point.
    i = h.degrees()[0]
    while u and u.degrees()[0] >= i:
        j = u.degrees()[0]
        u = u * lc(h) - t ** (j - i) * h * lc(u)
    return u


G, U = prem(L, D), prem(R, D)
assert lc(D) == 2 * k**2 and G.degrees()[0] == U.degrees()[0] == 1
exclude = x * k * (k - 1) * m * (m - 1) * (k**2 * (m + 1) * x + m - 1)


def strip(u):
    assert u
    return prod(p**n for p, n in u.factor()[1] if exclude % p)


Z = strip(zero)
E = strip(G.resultant(D, 0))
F = strip(U.resultant(D, 0))
T = strip(U.resultant(G, 0))
assert [h.degrees()[1:] for h in (Z, E, F, T)] == [
    (2, 2, 5),
    (5, 7, 10),
    (8, 11, 18),
    (6, 8, 13),
]
prs = [strip(Z.resultant(u, 1)) for u in (E, F, T)]
assert [h.degrees()[2:] for h in prs] == [(14, 21), (24, 40), (18, 29)]
assert not prs[0] % (2 * m * k + k + 1)
print("All projected degrees verified. Factor 2mk+k+1 retained.")
g = prs[0].resultant(prs[1], 2).gcd(prs[0].resultant(prs[2], 2))
p9 = 18 * k**9 - 32 * k**8 + 4103 * k**7 - 3236 * k**6 + 2895 * k**5
p9 += -2580 * k**4 + 717 * k**3 - 620 * k**2 + 59 * k - 44
p3 = k**3 - k**2 + 7 * k - 3
expected = k**174 * (k - 1) ** 111 * (k + 1) ** 14 * (k**2 + 3) ** 13
expected *= (3 * k + 1) ** 10 * (2 * k - 1) * p3 * p9
assert g and g * expected.leading_coefficient() == expected * g.leading_coefficient()
print("Final gcd, including all powers, verified.")

T0, X, M, K = sy.symbols("t x m k")


def sp(g):
    data = {e: sy.Rational(str(w)) for e, w in g.terms()}
    return sy.Poly.from_dict(data, (T0, X, M, K)).as_expr()


def fp(g):
    data = sy.Poly(g, T0, X, M, K).terms()
    return C.from_dict({e: f.fmpq(str(w)) for e, w in data})


def base(gs, var):
    return sy.groebner(list(map(sp, gs)), var, K, order="lex", domain=sy.QQ)


for poly, target in [
    (2 * k - 1, [M - 1, K - sy.Rational(1, 2)]),
    (3 * k + 1, [(M - 1) ** 3, K + sy.Rational(1, 3)]),
    (k + 1, [M * (M - 1) ** 2, K + 1]),
    (k**2 + 3, [1]),
    (p3, [1]),
]:
    assert list(base([*prs, poly], M)) == [sy.expand(z) for z in target]
print("All five exceptional factors excluded.")

P = sy.Poly(sp(p9), K)
for prime, pattern in [(7, [9]), (13, [1, 8]), (19, [2, 7])]:
    h = P.set_modulus(prime)
    assert h.degree() == 9 and h.is_sqf
    assert sorted(z.degree() for z, n in h.factor_list()[1]) == pattern
print("Squarefree modular degrees 9, 1+8, 2+7 at 7, 13, 19.")


def unique(gs, var):
    h = base([u % p9 for u in gs] + [p9], var)
    assert len(h) == 2 and h[1] == P.monic().as_expr()
    result = fp(var - h[0])
    assert result.degrees()[:3] == (0, 0, 0) and result.degrees()[3] < 9
    return result


ms = unique(prs, M)
xs = unique([u.compose(t, x, ms, k) for u in [Z, E, F, T]], X)
vs = unique([u.compose(t, xs, ms, k) for u in [D, L, R]], T0)
assert exclude.compose(t, xs, ms, k) % p9
print("Successive unique lifts in m, x and v. Excluded factors nonzero.")
field = sy.QQ.alg_field_from_poly(P)
k0 = field.unit


def lift(g):
    terms = sy.Poly(sp(g), K).terms()
    return sum((field.convert(w) * k0**i for (i,), w in terms), field.zero)


m0, x0, v0 = map(lift, [ms, xs, vs])
R, t = ring("t", field)
a = (t - x0) * (t - k0 * x0)
plus = (t - k0 * x0) ** 2 * ((m0 + 1) * t + (m0 - 1) / k0**2)
minus = (t - x0) ** 2 * (m0 - 1) * (t - 1)
b = (plus + minus).exquo(2 * t * m0)
c = (plus - minus) / 2
N = (m0 - 1) * ((m0 + 1) * t + (m0 - 1) / k0**2)
L = a**2 * N - t * b**2 * m0**2
r = t - k0 * x0 + (k0 * x0 - x0) * (k0 * x0 - 1) / (2 * m0)
D = (c + m0 * (m0 - 1) * (t - x0) * r).exquo(t - k0 * x0)
d = t - v0
J = D.exquo(d)
S = L.exquo(d)
e = (J * a * b - r * S).exquo(c)
p = (J * b * c - a * N * e).exquo(S)
q = (J * a * c - m0 * m0 * t * b * e).exquo(S)
A, B, C = a * p, b * q, c * r
assert B - A == d * e and C - A == t * d * e
X, Y, Z = C * (A + B), B * (A + C), A * (B + C)
H = J * X + p * q * c * e
assert H - J * Y == m0 * m0 * t * p * b * r * e and H - J * Z == a * q * r * e * N
assert [k.degree() for k in [H, X, Y, Z, J]] == [8, 8, 7, 7, 1]
assert (X - Z) * (X + Z - Y) == t * (Y - Z) * (Y + Z - X)


def gcd(fs):
    return reduce(lambda a, b: a.gcd(b), fs).monic()


ff = [R.zero, H, J * X, J * Z, J * Y]
assert gcd(ff) == R.one
ts = [(x0 - y1) * (y1 - z) * (z - x0) for x0, y1, z in combinations(ff, 3)]
gcdp = gcd(ts)
assert len(ts) == 10 and all(ts) and max(t.degree() for t in ts) == 26
assert gcdp.degree() == 17 and gcd([gcdp, gcdp.diff(t)]) == R.one
facs = dict(zip("2 35 14 34 15 45 13 12 1 25".split(), [J, a, p, b, q, c, r, d, e, t]))
assert prod(facs.values()).monic() == gcdp
built = ""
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
    built += str(finite.degree() + inf)
assert built == word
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
    return sy.Poly.from_list(h.to_list(), K, domain=sy.QQ)


bits = [v for v in tags if v in facs and facs[v].degree() >= 2]
assert bits == ["1", "14", "15", "34", "35", "45"]
ds = [disc(facs[v]) for v in bits]
rows = []
for (lo, hi), mu in P.intervals(eps=sy.Rational(1, 10**100)):
    assert mu == 1 and all(d0.count_roots(lo, hi) == 0 for d0 in ds)
    sig = [int(sy.sign(d0.eval(lo))) for d0 in ds]
    mask = sum(2**i for i, v in enumerate(sig) if v < 0)
    print("Discriminant signs", sig, "mask", mask, "rho", 18 - 2 * mask.bit_count())
    rows.append(mask)
assert rows == [8] and sig == [1, 1, 1, -1, 1, 1]
assert P.count_roots(0, 1) == 1
print("Classes C 9, R 1, Q 0. Minimum degree 9, group S9.")
prime = 29140373
assert sy.isprime(prime)
assert P.discriminant() == 2**32 * 3**7 * 107**2 * prime * 115530756827**2
path = Path(__file__).resolve().parents[1] / "data" / "trace161.txt"
trace = sy.Poly.from_list(list(map(int, path.read_text().split())), K)
assert trace.degree() == 17 and trace.discriminant() % prime
assert 1187 % prime and 9 * 136 == 1224 and 9 * 391680 == 3525120
print("Discriminants verified. Joint minima 1224 and 3525120.")

from math import perm, factorial


def degree(u, s, r):
    return perm(9, u) * perm(4, s) * 2 ** min(r, 16) * perm(17, r)


assert degree(1, 1, 1) == 1224
assert degree(1, 2, 3) == 3525120
assert degree(9, 4, 17) == factorial(9) * factorial(4) * 2**16 * factorial(17)
for u in range(10):
    for s in range(5):
        for r in range(18):
            unused = 17 - r
            stabilizer = (
                factorial(9 - u)
                * factorial(4 - s)
                * factorial(unused)
                * 2 ** max(0, unused - 1)
            )
            assert degree(u, s, r) * stabilizer == degree(9, 4, 17)
print("All 900 index calculations, including selections meeting all 17 pairs.")
