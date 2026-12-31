"""Two labelled classes of 000002223221220 over a common cubic field."""

import limit
from functools import reduce
from itertools import combinations
from math import prod

import sympy as sp
from sympy.polys.rings import ring


def classify(case):
    z = sp.Symbol("z")
    poly = (
        21 * z**3 - 41 * z**2 + 47 * z - 19
        if case == "A"
        else 19 * z**3 - 47 * z**2 + 41 * z - 21
    )
    q = sp.Poly(poly, z, domain=sp.QQ)
    assert q.is_irreducible and q.count_roots() == 1
    (((left, right), count),) = q.intervals(eps=sp.Rational(1, 10**18))
    assert count == 1
    L = sp.QQ.alg_field_from_poly(q)
    R, x = ring("x", L)
    r = L.unit
    t = (3 - r) / (1 - 3 * r)
    A, B = r * r - 1, r * r - 6 * r + 1

    def sign(a):
        p = sp.Poly.from_list(
            [sp.Rational(str(c)) for c in a.to_list()], z, domain=sp.QQ
        )
        assert p and p.eval(left) and not p.count_roots(left, right)
        return 1 if p.eval(left) > 0 else -1

    f, g = [], []
    c = (L.one, -r, -L.one / r)
    d = (-t, -L.one / t, L.one)
    if case == "A":
        k = -(189 * r * r - 246 * r + 261) / 8
        l = (7 * r * r - 2 * r - 1) / 8
        N = x * (x - 1)
        for a, b, h in zip(c, (L.one, -t, -L.one / t), (-r, -L.one / r, L.one)):
            p, u = k * a, l * h
            f.append((b - u) + (p - b) * x)
            g.append(p * (b - u) + u * (p - b) * x)
    else:
        a = 99 * r * r - 90 * r + 65
        assert sign(a - 2) == 1
        s = (a + 2) / (a - 2)
        m = -(57 * r * r - 198 * r + 169) / 144
        for b, h in zip(c, d):
            delta = (b - 2 * m * h) / (2 * b * s)
            f.append(x + delta)
            g.append(m * h * x + b * (2 * delta - 1) / 4)
            assert not (g[-1] - b * (1 - 2 * s * x) * f[-1] / 2) % (
                x * x - L.one / (4 * s)
            )
        N = x * x - L.one / (4 * s)
    assert all(u.gcd(v) == R.one for u, v in zip(f, g))
    X = [f[i - 2] * g[i - 1] - f[i - 1] * g[i - 2] for i in range(3)]
    Z = prod(X)
    S = [a * a * b * h for a, b, h in zip(X, f, g)]
    E = 2 * A * sum(S) + B * Z
    P = B * E + A * A * Z
    C = [2 * A * v + A * sum(S) + B * Z for v in S]
    W = [C[0], C[1].exquo(N), C[2].exquo(N)]
    U, V = f[0] * g[0] * f[2], f[1] * g[1] * g[2]
    assert U.degree() == V.degree() == 3

    def inv(a, m):
        u, _, h = a.gcdex(m)
        assert h == R.one
        return u

    K = (P * V * inv(N * V, U) - P * U * inv(N * U, V)) % (U * V)
    assert K.degree() == 3 and (N * K) ** 2 == P**2 - 64 * A**3 * E * U * V
    H = Z * K
    T = [N * W[1] * W[2], W[0] * W[2], W[0] * W[1]]
    F = [(sum(T) - 2 * v + H) / 2 for v in T] + [H, R.zero]
    assert all(v.degree() == 9 for v in F[:4])
    assert all(F[i] * (F[i] - H) == 2 * A * prod(W) * S[i] for i in range(3))
    Q = (
        5 * H**2
        - 5 * sum(y * y for y in T)
        + 6 * sum(u * v for u, v in combinations(T, 2))
    )
    assert Q == 8 * B * Z * prod(W)
    theta = (A / B) ** 2
    assert 2 * sum(v**2 for v in S) - sum(S) ** 2 == Z**2
    assert 5041 * theta**3 + 940 * theta**2 + 8 * theta - 4 == L.zero
    assert sp.Poly(5041 * z**3 + 940 * z**2 + 8 * z - 4, z).is_irreducible
    assert q.discriminant() == -704512

    def gcd(polys):
        return reduce(lambda a, b: a.gcd(b), polys)

    assert gcd(F) == R.one
    products = [(u - v) * (v - h) * (h - u) for u, v, h in combinations(F, 3)]
    assert all(products) and max(v.degree() for v in products) == 27
    D = gcd(products)
    assert D.degree() == 18 and D.gcd(D.diff(x)) == R.one
    splits = [
        gcd(
            F[i] - F[j]
            for i, j in combinations(range(5), 2)
            if (i in pair) == (j in pair)
        )
        for size in (1, 2)
        for pair in combinations(range(5), size)
    ]
    assert "".join(str(v.degree()) for v in splits) == "000002223221220"
    assert prod(splits) == D
    signs = [sign(v.discriminant()) for v in splits if v.degree() >= 2]
    mask = sum(1 << i for i, h in enumerate(signs) if h < 0)
    assert mask == (8 if case == "A" else 0)
    print(
        "Case", case, "degree 18, simple, mask", mask, "rho", 18 - 2 * mask.bit_count()
    )


for name in ("A", "B"):
    classify(name)
