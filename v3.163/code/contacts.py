"""The contact factors of v3.162 (36) for 000002223221220."""

import limit
from functools import reduce
from itertools import combinations
from math import prod

import flint as fl
import sympy as sp
from sympy.polys.rings import ring

R = fl.fmpq_mpoly_ctx.get(("k", "l", "x"))
k, l, x = R.gens()
one = R.constant(1)
z = sp.Symbol("z")


def co(p, i):
    return R.from_dict({(a, b, 0): t for (a, b, c), t in p.terms() if c == i})


def det(p, q):
    return p[0] * q[1] - p[1] * q[0]


def contact(i, j):
    nodes = [
        [(k, one), (-3 * k, one), (-k, 3 * one)],
        [(one, one), (-3 * i * one, one), (-one, 3 * i * one)],
        [(-3 * j * l, one), (-l, 3 * j * one), (l, one)],
    ]
    f, g = [], []
    for p, q, d in zip(*nodes):
        a, b = [det(q, d) * p[h] + x * det(p, q) * d[h] for h in range(2)]
        v = a.gcd(b)
        assert v.degrees()[2] == 0
        g.append(a / v)
        f.append(b / v)
    X = [f[t - 2] * g[t - 1] - f[t - 1] * g[t - 2] for t in range(3)]
    Z = prod(X)
    S = [a * a * b * c for a, b, c in zip(X, f, g)]
    E = 2 * sum(S) - Z
    N = x * (x - 1)
    J = ((Z - E) ** 2 - 64 * E * prod(f + g)) / N**2
    assert J.degrees()[2] <= 6
    C = [2 * s + sum(S) - Z for s in S]
    W = [C[0], C[1] / N, C[2] / N]
    bad = k * l * prod(a.resultant(b, "x") for a, b in zip(f, g))
    bad *= prod(a.resultant(b, "x") for a, b in combinations(X, 2))

    def strip(p):
        assert p
        while not (h := p.gcd(bad)).is_constant():
            p = p / h
        return p

    def tests(c):
        a, b, d, e, m, n, p = c
        u = 4 * a * d - b * b
        v = 8 * a * a * e - b * u
        return [
            u * u + 4 * b * v - 64 * a**3 * m,
            u * v - 64 * a**4 * n,
            v * v - 256 * a**5 * p,
        ]

    c = [co(J, h) for h in range(7)]
    eq = [strip(p) for p in tests(c) + tests(c[::-1])]
    q = sp.Poly(27 * z**2 + 26 * z + 27 if i else 7 * z**3 - 14 * z**2 + 5 * z - 1, z)
    assert q.is_irreducible

    def evaluate(p, a, b, y, L):
        return sum(
            (
                L.convert(sp.Rational(str(w))) * a ** int(u) * b ** int(v) * y ** int(h)
                for (u, v, h), w in p.terms()
            ),
            y * 0,
        )

    def lift(L, a):
        U, b = ring("l", L)
        pol = [evaluate(h, a, b, U.one, L) for h in eq]
        common = reduce(lambda h, t: h.gcd(t), pol).monic()
        return b, common, evaluate(bad, a, b, U.one, L)

    if not i:
        b, h, B = lift(sp.QQ, sp.QQ(-1, 2))
        assert h == ((b + 1) ** 2 if j else (b - sp.QQ(1, 2)) ** 2)
        assert not B % h
        root = "1/2" if not j else "-1"
        print("Assignments", (3, 0, 3*j), "at k = -1/2: forbidden double root l =", root)

    L = sp.QQ.alg_field_from_poly(q)
    a = L.unit
    b, h, B = lift(L, a)
    b0 = (
        -9 * (a + 1) / 28
        if i
        else (56 * a * a - 21 * a + 4) / 3 if j else (91 * a * a - 36 * a + 8) / 3
    )
    assert h == b - b0 and B % h
    _, y = ring("x", L)
    vals = [evaluate(p, a, b0, y, L) for p in W]
    assert [p.degree() for p in vals] == [5, 3, 4]
    degrees = tuple(p.gcd(q).degree() for p, q in combinations(vals, 2))
    assert degrees == ((0, 1, 0) if i else (1, 0, 0))
    print("Assignments", (3, 3 * i, 3 * j), "pairwise gcd degrees", degrees)


for i, j in [(1, 0), (0, 1), (0, 0)]:
    contact(i, j)
