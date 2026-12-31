"""Recover both signs and check both real embeddings of the dependent family."""

import limit
from math import prod
from itertools import combinations
from functools import reduce
import sympy as sp
from sympy.polys.rings import ring

s, z = sp.symbols("s z")
Q = sp.Poly(19 * s**4 + 108 * s**3 - 78 * s**2 + 108 * s + 19, s)
K = sp.QQ.alg_field_from_poly(Q)
r = K.unit
k = (-9329 * r**3 - 42711 * r**2 + 101749 * r - 71269) / 247808
j = (-4807 * r**3 - 37641 * r**2 - 29581 * r - 3211) / 247808
t = (3 - r) / (1 - 3 * r)
T, x = ring("x", K)
g = [
    (1 - x) * k - x * (K.one / t) - (x * x - x) * r * j,
    -(1 - x) * r * k + x - (x * x - x) * (j / r),
    -(1 - x) * (k / r) - x * t + (x * x - x) * j,
]
f = [T.one] * 3
A, B = r * r - 1, r * r - 6 * r + 1
X = [g[i - 1] - g[i - 2] for i in range(3)]
U = prod(X)
S = [v * v * w for v, w in zip(X, g)]
N = [x, x - 1, T.one]
Cs = [(2 * v + sum(S)) * A + U * B for v in S]
W = [Cs[i].exquo(N[i - 2] * N[i - 1]) for i in range(3)]
E = sum(S) * (2 * A) + U * B
P = E * B + U * A**2
J = (P**2 - E * prod(g) * (64 * A**3)).exquo(prod(N) ** 2)
assert Q.is_irreducible and Q.count_roots(-sp.oo, sp.oo) == 2
intervals = Q.intervals(eps=sp.Rational(1, 10**30))
assert len(intervals) == 2
assert all(m == 1 and b < 0 for (a, b), m in intervals)
assert k and j and t and t != r and A and B
assert sum(X) == 0 and all(h.degree() == 2 for h in X)
assert all(h.degree() == 4 for h in W)
assert J.degree() == 6
root0 = (-36916071 * r**3 - 204519503 * r**2 + 180888263 * r - 235103473) / 17803456
assert root0 and root0 * root0 == J[(0,)]
root = T(root0)
for degree in range(1, 4):
    coeff = (J.get((degree,), K.zero) - (root * root).get((degree,), K.zero)) / (
        2 * root0
    )
    root += x**degree * coeff
assert root**2 == J
Ps = [W[i - 1] * W[i - 2] * N[i] for i in range(3)]
theta = A * A / (B * B)
assert 361 * theta * theta - 46 * theta - 11 == K.zero
print("Irreducible quartic, two real roots, cubic square root and invariant verified.")


def count_roots(h, lo, hi):
    seq = [h, h.diff(x)]
    while seq[-1].degree() > 0:
        v = -(seq[-2] % seq[-1])
        assert v
        seq.append(v)
    signs = []
    for p in seq:
        c = sp.Poly.from_list(p.LC.to_list(), s, domain=sp.QQ)
        assert c.count_roots(lo, hi) == 0
        signs.append(int(sp.sign(c.eval(lo))))

    def variations(side):
        values = [a * side ** p.degree() for a, p in zip(signs, seq)]
        return sum(a != b for a, b in zip(values, values[1:]))

    return variations(-1) - variations(1)


def gcd(values):
    return reduce(lambda a, b: a.gcd(b), values).monic()


for eps in [1, -1]:
    H = eps * U * root
    F = [(sum(Ps) - 2 * p + H).exquo(T(2)) for p in Ps] + [H, T.zero]
    assert gcd(F).degree() == 0 and max(p.degree() for p in F) == 9
    assert 5 * H**2 - 5 * sum(p * p for p in Ps) + 6 * sum(
        u * v for u, v in combinations(Ps, 2)
    ) == prod(W) * U * (8 * B)
    for i in range(3):
        assert F[i] * (F[i] - H) == prod(W) * S[i] * (2 * A)
        assert F[(i + 1) % 3] + F[(i + 2) % 3] - H == Ps[i]
    products = [(a - b) * (b - c) * (c - a) for a, b, c in combinations(F, 3)]
    assert (
        len(products) == 10
        and all(products)
        and max(h.degree() for h in products) == 27
    )
    D = gcd(products)
    assert D.degree() == 18 and D.gcd(D.diff(x)).degree() == 0
    factors = {}
    for size in (1, 2):
        for pair in combinations(range(5), size):
            gg = gcd(
                [
                    F[i] - F[j]
                    for i, j in combinations(range(5), 2)
                    if (i in pair) == (j in pair)
                ]
            )
            assert gg.degree() == (2 if size == 2 and pair != (3, 4) else 0)
            if gg.degree() > 0:
                factors[pair] = gg
    assert len(factors) == 9 and prod(factors.values()) == D
    for i in range(3):
        assert factors[tuple(sorted({0, 1, 2} - {i}))] == X[i].monic()
        assert factors[i, 3] * factors[i, 4] == W[i].monic()
    for (lo, hi), _ in intervals:
        assert all(count_roots(h, lo, hi) == 2 for h in factors.values())
    print(
        "Sign",
        eps,
        "primitive, ten products, nine quadratic splits, 18 real simple roots at both embeddings.",
    )
