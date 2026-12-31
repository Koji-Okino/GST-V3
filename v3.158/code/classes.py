"""Reconstruct six mixed-branch parameter triples over exact cubic fields.

The two reciprocal representatives are from [1, (33)]. For the two
nonreciprocal cubic equations the ordered pair (k,l) is used both ways.
All real signs are certified in the unique real embedding of each field.
"""

import limit
from functools import reduce
from itertools import combinations
from math import prod

import sympy as sp
from sympy.polys.rings import ring

s, z = sp.symbols("s z")
M14 = sp.Poly(9 * s**3 - 77 * s**2 + 11 * s - 31, s)
B3 = sp.Poly(21 * s**3 - 41 * s**2 + 47 * s - 19, s)
B4 = sp.Poly(19 * s**3 - 47 * s**2 + 41 * s - 21, s)
THETA14 = sp.Poly(2401 * z**3 - 24500 * z**2 - 6712 * z - 484, z)
THETA18 = sp.Poly(5041 * z**3 + 940 * z**2 + 8 * z - 4, z)
PAIRS = list(combinations(range(5), 2))


def parameters(name, r):
    if name == "M14":
        k = (-117 * r * r + 1082 * r + 103) / 616
        return k, k
    if name == "M18":
        k = (57 * r * r - 2 * r - 19) / 56
        return k, k
    if name == "b3":
        return (21 * r * r + 22 * r - 55) / 24, (553 * r * r + 206 * r - 371) / 760
    assert name == "b4"
    return (-437 * r * r + 682 * r - 649) / 840, (-8075 * r * r + 7606 * r - 5847) / 56


def real_signs(field):
    # Horner arithmetic on a rational isolating interval. Each interval
    # used for a sign test must omit zero, even after rounding outwards.
    (((lo, hi), order),) = field.intervals(eps=sp.Rational(1, 10**120))
    assert order == 1 and lo > 0 and field.eval(lo) * field.eval(hi) < 0

    def sign(h):
        v = w = sp.Integer(0)
        for c in h.to_list():
            corners = (lo * v, lo * w, hi * v, hi * w)
            v, w = min(corners) + sp.Rational(c), max(corners) + sp.Rational(c)
        assert v * w > 0
        return 1 if v > 0 else -1

    return sign


def sturm(h, x, sign):
    seq = [h, h.diff(x)]
    while seq[-1].degree() > 0:
        term = -(seq[-2] % seq[-1])
        assert term
        seq.append(term)
    assert seq[-1].degree() == 0
    leading = [sign(u.LC) for u in seq]

    def variations(side):
        signs = [a * side ** u.degree() for a, u in zip(leading, seq)]
        return sum(a != b for a, b in zip(signs, signs[1:]))

    return variations(-1) - variations(1)


def gcd(polys):
    return reduce(lambda a, b: a.gcd(b), polys).monic()


def check_splits(F, X, W, x, sign):
    # The common zero form is included in F. A triple of affine degree
    # 27 excludes any extra common factor at infinity.
    assert gcd(F).degree() == 0 and max(h.degree() for h in F) == 9
    triples = [(a - b) * (b - c) * (c - a) for a, b, c in combinations(F, 3)]
    assert len(triples) == 10 and all(triples)
    assert max(v.degree() for v in triples) == 27
    D = gcd(triples)
    assert D.degree() == 18 and D == prod(X + W).monic()
    assert D.gcd(D.diff(x)).degree() == 0

    factors = {}
    for pair in PAIRS:
        within = []
        across = []
        for i, j in PAIRS:
            same = (i in pair) == (j in pair)
            (within if same else across).append(F[i] - F[j])
        v = gcd(within)
        assert v.degree() == (0 if pair == (3, 4) else 2)
        assert all(v.gcd(u).degree() == 0 for u in across)
        factors[pair] = v
    assert prod(factors.values()) == D
    for i in range(3):
        assert factors[tuple(sorted({0, 1, 2} - {i}))] == X[i].monic()
        assert factors[i, 3] * factors[i, 4] == W[i].monic()

    roots = [sturm(factors[p], x, sign) for p in PAIRS[:-1]]
    assert all(n in (0, 2) for n in roots)
    mask = sum(1 << i for i, n in enumerate(roots) if n == 0)
    return mask, sum(roots)


def verify(name, field, swapped, expected_roots, expected_masks):
    assert field.degree() == 3 and field.is_irreducible
    assert field.discriminant() == (-53788672 if name == "M14" else -704512)
    K = sp.QQ.alg_field_from_poly(field)
    r = K.unit
    sign = real_signs(field)
    k, l = parameters(name, r)
    if swapped:
        k, l = l, k
    reciprocal = name in ("M14", "M18")
    assert (k == l) == reciprocal
    assert sign(k) == sign(l) == (1 if reciprocal else -1)
    A, B = r * r - 1, r * r - 6 * r + 1
    assert r * A * B * (r - 3) * (3 * r - 1)
    theta = A**2 / B**2
    minimum = THETA14 if name == "M14" else THETA18
    assert minimum.degree() == 3 and minimum.is_irreducible
    assert not sum(K.convert(c) * theta**i for (i,), c in minimum.terms())
    elimination = sp.resultant(
        field.as_expr(), (s**2 - 1) ** 2 - z * (s**2 - 6 * s + 1) ** 2, s
    )
    assert sp.Poly(elimination, z).monic() == minimum.monic()
    assert sign(theta) > 0 and theta != K.one

    # Mixed interpolation and the reconstructed split factors of [1, (28)-(29)].
    T, x = ring("x", K)
    y, z0 = 1 - 3 * r, 3 - r
    a, b = l * y - r * z0, y + k * z0
    c, d = k * y - r * z0, y + l * z0
    f = [a - x * (l * b), x * (r * l * (1 + r * k)) - (1 + r * l), r * d + x * (l * c)]
    g = [k * a + x * (r * b), r * k * (1 + r * l) - x * (1 + r * k), x * c - k * d]
    assert all(h.degree() == 1 for h in f + g)
    assert all(u.gcd(v).degree() == 0 for u, v in zip(f, g))
    for i, (u, v) in enumerate(zip(f, g)):
        assert v[(0,)] == u[(0,)] * [k, -r * k, -k / r][i]
        assert (
            v.evaluate(x, K.one) == u.evaluate(x, K.one) * [-y / z0, K.one, -z0 / y][i]
        )
        assert v.LC == u.LC * [-r / l, -K.one / (r * l), K.one / l][i]
    X = [f[i - 2] * g[i - 1] - f[i - 1] * g[i - 2] for i in range(3)]
    det = sum(
        X[i][(0,)] * (X[i - 2][(1,)] * X[i - 1][(2,)] - X[i - 1][(1,)] * X[i - 2][(2,)])
        for i in range(3)
    )
    assert det
    U = prod(X)
    S = [u * u * v * w for u, v, w in zip(X, f, g)]
    assert 2 * sum(h * h for h in S) - sum(S) ** 2 == U**2
    N = [x, x - 1, T.one]
    Cs = [(2 * u + sum(S)) * A + U * B for u in S]
    W = [Cs[i].exquo(N[i - 2] * N[i - 1]) for i in range(3)]
    assert [u.degree() for u in X + W] == [2, 2, 2, 4, 4, 4]
    assert [sturm(h, x, sign) for h in X + W] == expected_roots
    assert all(u.gcd(v).degree() == 0 for u, v in combinations(X + W, 2))
    E = sum(S) * (2 * A) + U * B
    P = E * B + U * A**2
    J = (P**2 - E * prod(f + g) * (64 * A**3)).exquo(prod(N) ** 2)
    assert J.degree() == 6

    # Fix the sign at the zero of f_1, and then test both choices.
    xi = -f[0][(0,)] / f[0][(1,)]
    a, b, c, d = [J[(i,)] for i in range(4)]
    assert a
    m = 4 * a * c - b * b
    n = 8 * a * a * d - b * m
    D = x**3 * n + x * x * (2 * a * m) + x * (8 * a * a * b) + 16 * a**3
    assert D**2 == J * (256 * a**5)
    value = P.evaluate(x, xi)
    divisor = D.evaluate(x, xi) * xi * (xi - 1)
    assert value and divisor
    root = D * (value / divisor)
    assert root**2 == J

    Ps = [W[i - 1] * W[i - 2] * N[i] for i in range(3)]
    assert all(h.degree() <= 9 for h in Ps)
    product = prod(W)
    masks = []
    tuples = []
    for eps in (1, -1):
        H = eps * U * root
        F = [(sum(Ps) - 2 * q + H).exquo(T(2)) for q in Ps] + [H, T.zero]
        for i in range(3):
            assert Ps[i] == F[(i + 1) % 3] + F[(i + 2) % 3] - H
            assert F[i] * (F[i] - H) == product * S[i] * (2 * A)
        Q = (
            5 * H**2
            - 5 * sum(h * h for h in Ps)
            + 6 * sum(u * v for u, v in combinations(Ps, 2))
        )
        assert Q == product * U * (8 * B)
        delta = [4 * h * (h - H) for h in F[:3]]
        assert 2 * sum(u * u for u in delta) - sum(delta) ** 2 == Q**2 * theta
        mask, rho = check_splits(F, X, W, x, sign)
        assert rho == sum(expected_roots)
        masks.append(mask)
        tuples.append([u.exquo(T(H.LC)) for u in F])
    assert masks == expected_masks
    print(
        name,
        "swapped" if swapped else "ordered",
        "k,l signs",
        sign(k),
        sign(l),
        "X,W roots",
        expected_roots,
        "rho",
        sum(expected_roots),
        "masks (+,-)",
        masks,
    )
    return tuples


def check_inverse(first, second):
    # Map b4 into the b3 field by r4 -> 1/r3. The opposite square-root
    # choices give identical labelled tuples after common normalization.
    K = first[0][0].ring.domain
    r = K.unit
    inv = K.one / r
    assert not sum(K.convert(c) * inv**i for (i,), c in B4.terms())
    assert all(
        a * b == K.one for a, b in zip(parameters("b3", r), parameters("b4", inv))
    )

    def transport(h):
        v = K.zero
        for c in h.to_list():
            v = v * inv + K.convert(c)
        return v

    for src, dst in zip(first, reversed(second)):
        for f, g in zip(src, dst):
            assert f == f.ring.from_dict({m: transport(c) for m, c in g.items()})


verify("M14", M14, False, [0, 2, 0, 4, 4, 4], [17, 17])
verify("M18", B3, False, [2, 2, 2, 4, 4, 4], [0, 0])
for swapped in (False, True):
    roots = [2, 2, 2, 2, 4, 4] if swapped else [2, 2, 2, 4, 4, 2]
    masks = [4, 8] if swapped else [128, 256]
    first = verify("b3", B3, swapped, roots, masks)
    second = verify("b4", B4, swapped, roots, masks[::-1])
    check_inverse(first, second)
print("Simultaneous inversion identifies b3 and b4 for both orders and both signs.")
print(
    "Verified primitive tuples, ten products, nine splits, simple gcd of degree 18, independent X and both cubic invariant polynomials."
)
