"""Exact reduction and reconstruction for octic profile 210001222011222.

The field generator k satisfies P34, called q below. The affine factor q in
the paper is Q in this script. Calculations use lexicographic order with
t, v, x before k, so monic remainders always divide in the intended variable.
"""

import limit
from functools import reduce
from itertools import combinations
from math import prod
import sympy as sy
import flint as f

C = f.fmpq_mpoly_ctx.get(("t", "v", "x", "k", "j", "w"))
t, v, x, k, j, w = C.gens()
a = (t - x) * (t - k * x)
A = (t - x) ** 2 * (t + k * k)
B = (t - k * x) ** 2 * (t - 1)
b = (A + B) / (2 * t)
c = (A - B) / 2
g = (k * k + 2 * k * x - 2 * x + 1) / 2
L = a * a * (t + k * k) - t * b * b
assert c.subs({"t": 1}) == b.subs({"t": 1})
assert (t * b + c) * (t * b - c) == (t - 1) * a * a * (t + k * k)
assert c * c == a * a * (t + k * k) - t * L and L.degrees()[0] == 4
# E is kg times the unknown quadratic e.
E = k * g * (2 * t**2 + w * t) + 2 * j * b.subs({"t": 0})
V = k * (t + j) * b * c - a * (t + k * k) * E
R = 2 * k * (t + j) * b * c + a * (t + k * k) * E


def sub(p, h):
    return p.compose(h, v, x, k, j, w)


ell = sub(L, v)
S = (L - ell) / (t - v)
U = V % S
M = []
for i in range(4):
    p = U if i < 3 else sub(R, v)
    row = []
    for z, h in [(1, 0), (0, 1), (0, 0)]:
        row.append(
            C.from_dict(
                {
                    (0, b, c, d, 0, 0): a
                    for (l, b, c, d, r, s), a in p.terms()
                    if (l, r, s) == (i % 3, z, h)
                }
            )
        )
    assert row[0] * j + row[1] * w + row[2] == C.from_dict(
        {(0, b, c, d, r, s): a for (l, b, c, d, r, s), a in p.terms() if l == i % 3}
    )
    M.append(row)
# Factorization is used only to strip factors known to be nonzero.
exclude = x * k * (k - 1) * (x - 1) * (k + x) * (k * k + 1) * g


def strip(poly):
    assert poly
    keep = [(u, n) for u, n in poly.factor()[1] if exclude % u]
    assert len(keep) == 1 and keep[0][1] == 1
    return keep[0][0]


m = []
for i in [3, 2, 1, 0]:
    A, B, D = [r for h, r in enumerate(M) if h != i]
    det = sum(
        A[j] * B[(j + 1) % 3] * D[(j - 1) % 3] - A[j] * D[(j + 1) % 3] * B[(j - 1) % 3]
        for j in range(3)
    )
    m.append(strip(det % ell))
allr = [strip(ell.resultant(h, 1)) for h in m]
assert [tuple(map(int, u.degrees()[1:4])) for u in m] == [
    (3, 11, 18),
    (3, 9, 15),
    (3, 10, 15),
    (3, 10, 18),
]
assert [tuple(map(int, u.degrees()[2:4])) for u in allr] == [
    (10, 18),
    (28, 48),
    (30, 48),
    (32, 57),
]
print("Four minors and four resultants, all degrees and removed factors checked.")
d = allr[0].resultant(allr[1], 2)
for h in allr[2:]:
    d = d.gcd(allr[0].resultant(h, 2))
leading = [
    157464,
    1141614,
    -6830001,
    -42795216,
    229029201,
    462567024,
    -4955846733,
    6138460152,
    42031493541,
    -149050054728,
    -230888637385,
    3287517928568,
    -13507407020015,
    35956683167568,
    -71794409362709,
    114204666664032,
    -149303063643459,
    162984292019764,
]
P34 = sum(c0 * k**i for i, c0 in enumerate(leading + leading[-2::-1]))
expected = k**86 * (k - 1) ** 88 * (k + 1) ** 100 * (k * k + 3) ** 11 * P34
assert d and d * expected.leading_coefficient() == expected * d.leading_coefficient()
fac34 = P34.factor()[1]
assert len(fac34) == 1 and fac34[0][1] == 1
print("Gcd k^86 (k-1)^88 (k+1)^100 (k^2+3)^11 P34 up to scale. P34 irreducible.")


# Arithmetic modulo the current irreducible q in Q[k].
def coeff(p, i, n):
    return C.from_dict(
        {
            tuple(0 if z == i else y for z, y in enumerate(u)): a
            for u, a in p.terms()
            if u[i] == n
        }
    )


def inv(p):
    assert p and all(y == 0 for i, y in enumerate(p.degrees()) if i != 3)

    def un(h):
        return f.fmpq_poly([h[0, 0, 0, i, 0, 0] for i in range(h.degrees()[3] + 1)])

    a, b, _ = un(p).xgcd(un(q))
    assert a == 1
    return C.from_dict({(0, 0, 0, i, 0, 0): y for i, y in enumerate(b.coeffs())})


def longrem(a, b, i):
    """Remainder by a monic polynomial in variable i, reducing k at every step."""
    H = b.degrees()[i]
    assert coeff(b, i, H) == 1
    while a and a.degrees()[i] >= H:
        h = a.degrees()[i]
        a = (a - b * coeff(a, i, h) * C.gens()[i] ** (h - H)) % q
    return a


def gcds(ps, i, rem):
    """Monic gcd after specialization by rem."""
    a = rem(ps[0])
    for b in ps[1:]:
        b = rem(b)
        while b:
            if b.degrees()[i] == 0:
                return C.constant(1)
            if a.degrees()[i] < b.degrees()[i]:
                a, b = b, a
            b = (b * inv(coeff(b, i, b.degrees()[i]))) % q
            a, b = b, longrem(a, b, i)
    return (a * inv(coeff(a, i, a.degrees()[i]))) % q


for q, target in [(k + 1, (x - 1) ** 6), (k * k + 3, x**3)]:
    h = gcds(allr, 2, lambda p: p % q)
    assert h == target
print("Exceptional gcds (x-1)^6 and x^3.")
q = P34
# Primitive pseudo-remainders in x. All removed contents remain invertible.
degrees = []


def prs(a, b):
    while b.degrees()[2] > 1:
        H = b.degrees()[2]
        while a and a.degrees()[2] >= H:
            n = a.degrees()[2]
            a = a * coeff(b, 2, H) - b * coeff(a, 2, n) * x ** (n - H)
        w = coeff(a, 2, 0)
        for i in range(1, a.degrees()[2] + 1):
            w = w.gcd(coeff(a, 2, i))
        a = a / w
        a /= a.leading_coefficient()
        assert w % q
        a, b = b, a
        degrees.append(int(b.degrees()[2]))
    return b


h = prs(allr[1], allr[0]) % q
h = (h * inv(coeff(h, 2, 1))) % q
assert degrees == list(range(9, 0, -1)) and h.degrees()[2] == 1
assert all(not (longrem(u, h, 2) % q) for u in allr)
zz = gcds([ell, *m], 1, lambda p: longrem(p, h, 2))


def evalx(p):
    return longrem(longrem(p, h, 2), zz, 1) % q


assert zz.degrees()[1] == 1
entries = [[evalx(p) for p in row] for row in M]
A, B = entries[:2]
detI = inv((A[0] * B[1] - A[1] * B[0]) % q)
j0 = ((A[1] * B[2] - A[2] * B[1]) * detI) % q
w0 = ((A[2] * B[0] - A[0] * B[2]) * detI) % q
assert all(not ((u * j0 + z * w0 + b0) % q) for u, z, b0 in entries)
assert not evalx(ell) and evalx(exclude)
print("Linear in x, then linear in v. Unique j and w. All equations verified.")
# Reconstruct p, Q, r, then the original ordered forms over Q[k]/(P34).
es = E.compose(t, v, x, k, j0, w0)
a, b, c, g, S, es = map(evalx, [a, b, c, g, S, es])
J = ((t + j0) * inv(g * g % q)) % q
e = es * inv(k * g % q) % q


def exact(p):
    p = p % q
    u = 0
    while p and p.degrees()[0] >= 3:
        n = p.degrees()[0]
        u0 = coeff(p, 0, n) * t ** (n - 3)
        u += u0
        p = (p - u0 * S) % q
    assert not p
    return u


p = exact((t + j0) * b * c * inv(g) - a * (t + k * k) * e)
Q = exact((t + j0) * a * c * inv(g) - t * b * e)
r = exact((t + j0) * a * b - g * c * e)
c = c * inv(g) % q
d = t + zz - v
A, B, F = [p % q for p in (a * p, b * Q, c * r)]
assert (B - A - d * e) % q == 0 and (F - A - t * d * e) % q == 0
X, Y, Z = [p % q for p in (F * (A + B), B * (A + F), A * (B + F))]
H = (J * X + p * Q * c * e) % q
assert (H - J * Y - t * p * b * r * e * inv(g * g % q)) % q == 0
assert (H - J * Z - a * Q * r * e * (t + k * k) * inv(g * g % q)) % q == 0
assert [u.degrees()[0] for u in (J, a, p, b, Q, c, r, d, e, H, X, Y, Z)] == [
    1,
    2,
    2,
    2,
    2,
    2,
    2,
    1,
    2,
    9,
    8,
    7,
    7,
]
print("All three exact divisions and all form identities verified.")
# order 24531. A = 45,13 ; B = 34,15 ; C =35,14 ; D =12,1 ; t=25 ; infinity=24
tags = list("12345") + ["".join(z) for z in combinations("12345", 2)]
fac = dict(zip("2 45 13 34 15 35 14 12 1 25".split(), [J, a, p, b, Q, c, r, d, e, t]))
bits = [s for s in tags if s in fac and fac[s].degrees()[0] == 2]
l = sy.symbols("l")


def sp(p):
    return sy.Poly(
        [
            sy.Rational(str(p[0, 0, 0, i, 0, 0]))
            for i in reversed(range(p.degrees()[3] + 1))
        ],
        l,
        domain=sy.QQ,
    )


def disc(p):
    return sp((coeff(p, 0, 1) ** 2 - 4 * coeff(p, 0, 2) * coeff(p, 0, 0)) % q)


ds = [disc(fac[z]) for z in bits]
print("bits", bits, flush=True)
assert bits == ["1", "13", "14", "15", "34", "35", "45"]
masks = []
# Derivative bound certifies the sign on the entire rational interval.
for (lo, hi), mu in sp(q).intervals(eps=sy.Rational(1, 10**150)):
    assert mu == 1
    for poly in ds:
        bound = sum(
            abs(i * z) * max(1, abs(lo), abs(hi)) ** (i - 1)
            for (i,), z in poly.terms()
            if i
        )
        assert abs(poly.eval(lo)) > bound * (hi - lo)
    mask = sum(1 << i for i, z in enumerate(ds) if z.eval(lo) < 0)
    masks.append(mask)
    print("Root", len(masks), "mask", mask, "rho", 18 - 2 * mask.bit_count())
assert masks == [0, 0, 32, 32, 16, 16]
ff = [C.constant(0), H, (J * Z) % q, (J * X) % q, (J * Y) % q]
assert ((X - Z) * (X + Z - Y) - t * (Y - Z) * (Y + Z - X)) % q == 0


def degt(p):
    return p.degrees()[0]


# Verify prescribed divisibility and every multiplicity at infinity in the number field.
word = ""
for z in tags:
    diffs = [
        ff[i] - ff[j]
        for i, j in combinations(range(5), 2)
        if (str(i + 1) in z) == (str(j + 1) in z)
    ]
    inf = min(9 - degt(u) for u in diffs)
    assert inf == int(z == "24")
    if z in fac:
        u = fac[z]
        monic = u * inv(coeff(u, 0, degt(u))) % q
        assert all(not longrem(y, monic, 0) for y in diffs)
    word += str(inf + degt(fac[z]) if z in fac else inf)
assert word == "210001222011222"
print("Prescribed split divisibilities and infinity", word)
# Good specialization caps gcd degrees and proves primitivity and squarefreeness.
prime = 1009
root = 638


def specialize(poly):
    vals = [0] * (degt(poly) + 1)
    for (i, m, n, h, o, p), z in poly.terms():
        assert m == n == o == p == 0
        v = int(z.numerator) * pow(int(z.denominator), -1, prime) % prime
        vals[i] = (vals[i] + v * pow(root, h, prime)) % prime
    return f.nmod_poly(vals, prime)


assert not specialize(q)
assert specialize(q.derivative("k")) and q.leading_coefficient().numerator % prime
sm = list(map(specialize, ff))
assert [p.degree() for p in sm] == [-1, 9, 8, 9, 8]
for i, j in combinations(range(5), 2):
    assert (sm[i] - sm[j]).degree() == degt(ff[i] - ff[j]) >= 0


def mgcd(ps):
    return reduce(lambda a, b: a.gcd(b), ps)


assert mgcd(sm).degree() == 0
facm = {z: specialize(u) for z, u in fac.items()}
full = prod(facm.values())
assert full.degree() == 17 and full.gcd(full.derivative()).degree() == 0
for z in tags:
    gg = mgcd(
        [
            sm[i] - sm[j]
            for i, j in combinations(range(5), 2)
            if (str(i + 1) in z) == (str(j + 1) in z)
        ]
    )
    assert gg.degree() == (facm[z].degree() if z in facm else 0)
tr = [(u - y) * (u - z) * (y - z) for u, y, z in combinations(sm, 3)]
assert (
    len(tr) == 10
    and all(tr)
    and max(u.degree() for u in tr) == 26
    and mgcd(tr).degree() == 17
)
print(
    "Specialization mod 1009, k=638. Primitive, ten products, max degree 26, squarefree gcd 17 + 1."
)
