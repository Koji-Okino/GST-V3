"""Classify the independent all-even case at theta=1.
t1,t2,t3 are normalized to 1,u,v. C is the number of contacts.
The rows store homogeneous values as numerator, denominator.
"""

import limit
import sympy as s
from sympy.polys.rings import ring
from itertools import combinations
from functools import reduce
from math import prod
import flint as fl

R = fl.fmpq_mpoly_ctx.get(("u", "v", "x"))
u, v, x = R.gens()
T = [R.constant(1), u, v]


def cof(f, i):
    return R.from_dict({(a, b, 0): c for (a, b, m), c in f.terms() if m == i})


def get(C):
    D = [
        [(T[i], 1)] + ([(1, 0), (0, 1)] if i < C else [(-T[i], 3), (-3 * T[i], 1)])
        for i in range(3)
    ]
    f = []
    g = []
    for i in range(3):
        p, q, r = [D[j][(i - j) % 3] for j in range(3)]
        cross = lambda p, q: p[0] * q[1] - p[1] * q[0]
        a, b = [cross(q, r) * p[s] + cross(p, q) * x * r[s] for s in range(2)]
        g.append(a)
        f.append(b)
    X = [f[j - 2] * g[j - 1] - f[j - 1] * g[j - 2] for j in range(3)]
    S = [z * z * a * b for z, a, b in zip(X, f, g)]
    M = prod(X)
    E = 2 * sum(S) + M
    J = ((E + M) ** 2 - 64 * E * prod(f + g)) / (x * (x - 1)) ** 2
    W = [(2 * a + sum(S) + M) / n for a, n in zip(S, [x - 1, x, x * (x - 1)])]
    assert J.degrees()[2] == 6 and all(z.degrees()[2] == 4 for z in W)
    omega = (
        u
        * v
        * prod(z.resultant(q, "x") for z, q in zip(X, X[1:] + X[:1]))
        * prod(a.resultant(b, "x") for a, b in zip(f, g))
    )
    return J, omega, X, W, f + g, E + M


def polys(h):
    a, b, c, d, e, f, g = h
    m = 4 * a * c - b * b
    n = 8 * a * a * d - b * m
    return [
        m * m + 4 * b * n - 64 * a**3 * e,
        m * n - 64 * a**4 * f,
        n * n - 256 * a**5 * g,
    ]


def sat(f, o):
    while f:
        d = f.gcd(o)
        if d.is_constant():
            return f
        f = f / d
    return f


def cv(f, i):
    return R.from_dict({(a, 0, 0): c for (a, b, m), c in f.terms() if b == i})


def gg(f, g, p):
    f = f % p
    g = g % p
    while g:
        g = mon(g, p)
        l = g.degrees()[1]
        while f and f.degrees()[1] >= l:
            k = f.degrees()[1]
            f = (f * cv(g, l) - g * cv(f, k) * v ** (k - l)) % p
        f, g = g, mon(f, p) if f else f
    return f


def uni(z):
    return fl.fmpq_poly(
        [fl.fmpq(str(cv(z, 0)[j, 0, 0])) for j in range(z.degrees()[0] + 1)]
    )


def mon(f, p):
    h = uni(cv(f, f.degrees()[1]))
    d, m, _ = h.xgcd(uni(p))
    return f * sum(u**j * c for j, c in enumerate(m.coeffs())) % p


def check(C, expected, items):
    J, o, X, W, rows, P = get(C)
    h = [cof(J, j) for j in range(7)]
    A, B = [sat(f, o) for f in polys(h)[:2]]
    D = sat(polys(h[::-1])[0], o)
    G = A.resultant(B, "v").gcd(A.resultant(D, "v"))
    assert G and (G / expected).is_constant()
    print("contacts", C, "resultant gcd up to scale", expected)
    for p, target, collision in items:
        assert s.Poly(str(p).replace("^", "**"), s.Symbol("u")).is_irreducible
        d = mon(gg(gg(A, B, p), D, p), p)
        assert d == target
        assert mon(gg(d, o, p), p) == (d if collision else 1)
        print("  modulus", p, "gcd", d, "forbidden", collision)
    if C == 1:
        assert not o % (3 * u + 1)


check(3, u**6, [])
check(
    2,
    u**6 * (3 * u - 28) ** 2,
    [(3 * u - 28, v * v + 28 * v / 9 + fl.fmpq(28, 3), False)],
)
assert 28**2 - 4 * 9 * 84 < 0
p = 12 * u * u + 63 * u + 28
check(
    1,
    u**46 * (3 * u + 1) ** 18 * (u + 2) ** 2 * p,
    [(u + 2, v + fl.fmpq(1, 2), True), (p, v - 3 * u / 7, False)],
)
check(0, u**56 * (3 * u * u + 2 * u - 9), [(3 * u * u + 2 * u - 9, v + 3, True)])

# Reconstruct directly in the surviving quadratic field.
J, o, X, W, rows, P0 = get(1)
R1 = lambda f: f.compose(u, 3 * u / 7, x) % p
X = [R1(a) for a in X]
W = [R1(a) for a in W]
J = R1(J)
r, t = s.symbols("u x")
D = s.QQ.alg_field_from_poly(s.Poly(12 * r * r + 63 * r + 28, r))
U = D.unit
S, t = ring("x", D)


def mv(f):
    return sum(
        D.convert(s.Rational(str(n))) * U ** int(i) * t ** int(j)
        for (i, h, j), n in f.terms()
    )


J = mv(J)
X = list(map(mv, X))
W = list(map(mv, W))
h = [J[(i,)] for i in range(7)]
a, b, c, d = h[:4]
m = 4 * a * c - b * b
n = 8 * a * a * d - b * m
coeffs = [16 * a**3, 8 * a * a * b, 2 * a * m, n]
L = sum(c * t**i for i, c in enumerate(coeffs))

assert a and L**2 == J * 256 * a**5
f1 = mv(R1(rows[0]))
P = mv(R1(P0))
xi = -f1[(0,)] / f1[(1,)]
assert xi and xi != D.one


def at(f, xi):
    return sum(c * xi**i for (i,), c in f.items())


K = L * at(P, xi) / (at(L, xi) * xi * (xi - 1))
assert K * K == J
N = [t, t - 1, S.one]
Ps = [W[i - 2] * W[i - 1] * N[i] for i in range(3)]
H = K * prod(X)
F = [(Ps[i - 1] + Ps[i - 2] - Ps[i] + H) / 2 for i in range(3)] + [H, S.zero]
gcd = lambda zz: reduce(lambda a, b: a.gcd(b), zz)
assert gcd(F).degree() == 0 and max(z.degree() for z in F) == 9
V = [(a - b) * (b - c) * (c - a) for a, b, c in combinations(F, 3)]
assert all(V) and len(V) == 10 and max(z.degree() for z in V) == 27
assert gcd(V).degree() == 18 and gcd(V).monic() == prod(X + W).monic()
assert gcd(V).gcd(gcd(V).diff(t)).degree() == 0
T = prod(W)
for i in range(3):
    assert 4 * F[i] * (F[i] - H) == 8 * T * X[i] ** 2 * mv(R1(rows[i])) * mv(
        R1(rows[3 + i])
    )
assert 5 * H**2 - 5 * sum(y * y for y in Ps) + 6 * sum(
    a * b for a, b in combinations(Ps, 2)
) == 8 * T * prod(X)


def expr(c):
    return sum(s.Rational(str(a)) * r**j for j, a in enumerate(reversed(c.to_list())))


det = s.det(s.Matrix([[expr(f[(i,)]) for i in range(3)] for f in X]))
assert s.rem(det, 12 * r * r + 63 * r + 28, r) != 0


def disc(g):
    return expr(g.get((1,), D.zero) ** 2 - 4 * g[(0,)] * g[(2,)])


# Rational sign test for A+B*sqrt(105) by comparing squares.
def sign(z):
    a, b = s.expand(z).as_coeff_Add()
    b = s.cancel(b / s.sqrt(105))
    assert a.is_Rational and b.is_Rational and a * a != 105 * b * b
    return int(s.sign(a if a * a > 105 * b * b else b))


pairs = ["".join(c) for c in list(combinations("12345", 2))[:-1]]
seen = set()
for root in [(-63 - 5 * s.sqrt(105)) / 24, (-63 + 5 * s.sqrt(105)) / 24]:
    assert s.expand(12 * root**2 + 63 * root + 28) == 0
    for eps in [1, -1]:
        Y = [w.gcd(y + eps * H) for w, y in zip(W, Ps)]
        Z = [w.gcd(y - eps * H) for w, y in zip(W, Ps)]
        factors = [X[2], X[1], Y[0], Z[0], X[0], Y[1], Z[1], Y[2], Z[2]]
        G = [(Ps[i - 1] + Ps[i - 2] - Ps[i] + eps * H) / 2 for i in range(3)] + [
            eps * H,
            S.zero,
        ]
        for split, fac in zip(pairs, factors):
            assert fac.degree() == 2
            for i, j in combinations(range(5), 2):
                diff = G[i] - G[j]
                if (str(i + 1) in split) == (str(j + 1) in split):
                    assert not diff % fac
                else:
                    assert diff.gcd(fac).degree() == 0
        signs = [sign(disc(f).subs(r, root)) for f in factors]
        assert signs.count(1) == 4 and signs.count(-1) == 5
        masks = []
        for perm in ["12345", "23145", "31245"]:
            m = sum(
                2 ** pairs.index("".join(sorted(perm[int(j) - 1] for j in z)))
                for i, z in enumerate(pairs)
                if signs[i] < 0
            )
            masks.append(m)
            seen.add(m)
        print("u", root, "sign", eps, "masks", masks)
assert seen == {342, 299, 217, 186, 199, 309, 185, 214, 295, 341, 314, 203}
print(
    "Primitive tuple, independent X, theta=1, all splits, ten products, 18 simple roots, eight real, twelve masks verified."
)
