"""Profile 110002011131313. Elimination, exact reconstruction, signs and group."""

import limit
from functools import reduce
from itertools import combinations

import sympy as S
from sympy.polys.rings import ring

# Elimination from cubic interpolation. No division by the value 2*x+v.
u, t, x, j = S.symbols("u t x j")
Q = u**4 - 7 * u**3 + 20 * u**2 - 45 * u + 27
L = S.Rational(3, 2)
w, y = u**2 / 3, (u**2 - 2 * u + 3) / 2
v = 2 * x - u**2 + 2 * u
p, q, c, e, J = x - t, y - t, t - u, 2 * (t - w), j - t / 2
phi = 2 * x**2 - (u**2 - 2 * u) * x - u**2
assert S.expand(c**2 - (t - 1) * e * L - 2 * t * q) == 0
assert S.expand(c**2 - t * e * L - (2 * t + v) * p + phi) == 0
h = S.cancel(-2 * (J * p * q / L).subs(t, u) / (u * (u - w)) - 4 * u / 3)
r = J * p * q / L + t * (t - w) * (4 * t / 3 + h)
f = S.cancel(3 * u**2 * ((2 * t + v) * r - 2 * t * e * J * q).subs(t, x))
g = S.cancel(3 * u**2 * (t * r - (t - 1) * e * J * p).subs(t, y))
assert all(S.Poly(poly, u, x, j).degree(j) == 1 for poly in (f, g))
res = S.resultant(f, g, j)
outer = S.factor(S.resultant(res, phi, x))
assert S.expand(18 * outer + u**14 * (u - 3) ** 10 * (u - 1) ** 2 * Q) == 0
print("Resultant", outer)
rr = S.rem(res, phi, x)


def mod(pol):
    a, b = S.cancel(pol).as_numer_denom()
    return S.rem(a * S.invert(b, Q, u), Q, u)


def solve(poly, X):
    assert S.degree(poly, X) == 1
    assert mod(poly.diff(X)) != 0
    return mod(-poly.subs(X, 0) / poly.diff(X))


xx = solve(rr, x)
jj = solve(f.subs(x, xx), j)
assert 10 * xx == -(u**3) + 8 * u**2 - 23 * u + 18
assert S.expand(30 * jj + 21 * u**3 - 53 * u**2 + 183 * u - 108) == 0
assert not any(mod(pol.subs({x: xx, j: jj})) for pol in (phi, f, g))
print("x", xx, "j", jj)

# The cubic resolvent detects a pairing on the four roots.
m = S.Poly(Q, u)
assert m.is_irreducible and m.discriminant() == -5931900
assert S.Poly(Q, u, modulus=7).is_irreducible
_, a, b, c3, d4 = m.all_coeffs()
resolvent = t**3 - b * t**2 + (a * c3 - 4 * d4) * t + 4 * b * d4 - a * a * d4 - c3 * c3
assert S.expand(resolvent - (t - 11) * (t**2 - 9 * t + 108)) == 0
group_order = m.galois_group()[0].order()
assert group_order == 8
print("Discriminant", m.discriminant(), "pair resolvent", S.factor(resolvent))
assert m.count_roots(-S.oo, S.oo) == 2
print("Galois group order", group_order)

# Reconstruct over Q[u]/(Q). Use z for the polynomial variable t.
K = S.QQ.alg_field_from_poly(m)
R, z = ring("z", K)


def ev(pol):
    return sum(
        K.convert(coeff) * K.unit**i * z**n
        for (i, n), coeff in S.Poly(mod(pol.subs({x: xx, j: jj})), u, t).terms()
    )


p, q, c, e, J, r, V = [ev(pol) for pol in (p, q, c, e, J, r, 2 * t + v)]
d = (J * p * q + r * K.convert(L)).exquo(c)
a = (V * r - z * e * J * q).exquo(c)
b = (2 * z * r - (z - 1) * e * J * p).exquo(c)
A, B, C, D = a * p, b * q, c * r, d * e
assert B - A == D and C - A == z * D and not (A + B) % z
X, Y, Z = C * (A + B), B * (A + C), A * (B + C)
H = a * b * c * d
F = [H, R.zero, J * Z, J * X, J * Y]


def common(gs):
    return reduce(lambda v, w: v.gcd(w), gs).monic()


assert common(F).degree() == 0
assert (X - Z) * (X + Z - Y) == z * (Y - Z) * (Y + Z - X)
products = [(a - b) * (a - c) * (b - c) for a, b, c in combinations(F, 3)]
assert len(products) == 10 and all(products)
assert max(k.degree() for k in products) == 26
gcd = common(products)
assert gcd.degree() == 17 and gcd.gcd(gcd.diff(z)).degree() == 0

# Rebuild each weight from all within-block differences.
labels = list("12345") + ["".join(pair) for pair in combinations("12345", 2)]
forces = dict(
    zip("1 2 12 14 15 23 24 25 34 35 45".split(), [J, e, d, R.one, z, p, r, q, b, c, a])
)
word = ""
for name in labels:
    within = [
        F[i] - F[k]
        for i, k in combinations(range(5), 2)
        if (str(i + 1) in name) == (str(k + 1) in name)
    ]
    gg = common(within)
    inf = min(9 - v.degree() for v in within)
    assert gg == forces.get(name, R.one).monic() and inf == int(name == "14")
    word += str(gg.degree() + inf)
assert word == "110002011131313"
print(word, "primitive, ten nonzero products, maximum 26, squarefree gcd 17 + 1")


def disc(pol):
    a, b, c, d = [pol.get((i,), K.zero) for i in (3, 2, 1, 0)]
    if pol.degree() == 2:
        D = c * c - 4 * b * d
    else:
        D = (
            b * b * c * c
            - 4 * a * c**3
            - 4 * b**3 * d
            - 27 * a * a * d * d
            + 18 * a * b * c * d
        )
    return S.Poly.from_list(D.to_list(), u, domain=S.QQ)


# Reduced discriminants keep a constant sign throughout each interval.
for start, expected in [(825837763742, 15), (4476937873989, 0)]:
    lo, hi = S.Rational(start, 1000000000000), S.Rational(start + 1, 1000000000000)
    assert m.count_roots(lo, hi) == 1
    print("Isolating interval", lo, hi)
    signs = []
    for name in labels:
        if name in forces and forces[name].degree() >= 2:
            dd = disc(forces[name])
            assert dd.count_roots(lo, hi) == 0
            signs.append(int(S.sign(dd.eval(lo))))
    mask = sum(1 << i for i, sg in enumerate(signs) if sg < 0)
    assert mask == expected
    print("signs", signs, "mask", mask, "rho", 18 - 2 * mask.bit_count())
