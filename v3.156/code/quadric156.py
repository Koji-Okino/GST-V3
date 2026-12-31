"""Jet ranks and a cubic discriminant on the quadric with nine marks.

The modular tests use integer arithmetic and coefficient lists
in ascending powers over the prime field. Empty lists represent zero.
The final identities use SymPy in characteristic zero.
"""

import limit
from math import comb, isqrt

P = 10009
W = 4070
assert all(P % d for d in range(2, isqrt(P) + 1))
assert W * W % P == 5


def mark(p, q, r, h):
    # s = a_1/(a_0 + 7 a_1), t = b_1/(b_0 + 7 b_1), M=a b^T.
    a = 5 * (p + h) - 3 * (q + r)
    b = 4 * q - (6 + 2 * W) * r
    c = -4 * q + (6 - 2 * W) * r
    d = 5 * (p - h) - 3 * (q + r)
    assert (a * d - b * c) % P == 0

    def coord(x, y, u, v):
        if x % P == y % P == 0:
            x, y = u, v
        return y * pow(x + 7 * y, -1, P) % P

    return coord(a, c, b, d), coord(a, b, c, d)


def jets(nodes, m, n):
    cols = [(i, j) for i in range(m + 1) for j in range(n + 1)]
    return [
        [
            (
                comb(i, a) * comb(j, b) * pow(x, i - a, P) * pow(y, j - b, P) % P
                if i >= a and j >= b
                else 0
            )
            for i, j in cols
        ]
        for x, y in nodes
        for a, b in ((0, 0), (1, 0), (0, 1))
    ]


def reduce_matrix(matrix):
    rows = [r.copy() for r in matrix]
    height = len(rows)
    pivots = []
    for j in range(len(rows[0])):
        i = len(pivots)
        k = next((h for h in range(i, height) if rows[h][j]), None)
        if k is None:
            continue
        rows[k], rows[i] = rows[i], rows[k]
        scale = pow(rows[i][j], -1, P)
        rows[i] = [t * scale % P for t in rows[i]]
        for h in range(height):
            if h != i and rows[h][j]:
                z = rows[h][j]
                rows[h] = [(s - z * t) % P for s, t in zip(rows[h], rows[i])]
        pivots.append(j)
    return rows, pivots


def trim(a):
    while a and not a[-1]:
        a.pop()
    return a


def remainder(a, b):
    a = a.copy()
    inv = pow(b[-1], -1, P)
    while len(a) >= len(b):
        q = a[-1] * inv % P
        for j in range(1, len(b) + 1):
            a[-j] = (a[-j] - q * b[-j]) % P
        trim(a)
    return a


def discriminant(rows):
    # Coefficients of s^0,...,s^3, each of t-degree at most six.
    d, c, b, a = rows
    out = [0] * 25
    for coef, factors in (
        (1, [b, b, c, c]),
        (-4, [a, c, c, c]),
        (-4, [b, b, b, d]),
        (-27, [a, a, d, d]),
        (18, [a, b, c, d]),
    ):
        v = [coef]
        for factor in factors:
            product = [0] * (len(v) + 6)
            for i, x in enumerate(v):
                for j, y in enumerate(factor):
                    product[i + j] += x * y
            v = [x % P for x in product]
        out = [(x + y) % P for x, y in zip(out, v)]
    return trim(out)


points = [(1 + (i == 0), 1 + (i == 1), 1 + (i == 2), 0) for i in range(3)]
points += [
    (int(i == 0), int(i == 1), int(i == 2), h) for h in (-1, 1) for i in range(3)
]
marks = [mark(*point) for point in points]
assert len(set(marks)) == 9
print("prime", P, "square root of 5", W)
for direction in (1, -1):
    nodes = [x[::direction] for x in marks]
    ranks = []
    for m in range(1, 5):
        matrix = jets(nodes, m, 9 - m)
        rows, pivots = reduce_matrix(matrix)
        ranks.append(len(pivots))
        if m == 3:
            assert len(pivots) == 27
            (free,) = set(range(28)) - set(pivots)
            z = [0] * 28
            z[free] = 1
            for i, j in enumerate(pivots):
                z[j] = -rows[i][free] % P
            assert all(sum(t * v for t, v in zip(row, z)) % P == 0 for row in matrix)
            delta = discriminant([z[j : j + 7] for j in range(0, 28, 7)])
            assert len(delta) == 25
            a = delta
            b = trim([i * a[i] % P for i in range(1, len(a))])
            while b:
                a, b = b, remainder(a, b)
            assert len(a) - 1 == 9
            print(
                "order",
                direction,
                "free column (0-based)",
                free,
                "degree",
                len(delta) - 1,
                "leading",
                delta[-1],
                "gcd degree",
                len(a) - 1,
            )
    assert ranks == [18, 24, 27, 27]
    print("jet ranks", ranks)


def identities():
    import sympy as S
    from itertools import combinations

    p, q, r, h = S.symbols("p q r h")
    root = S.sqrt(5)
    M = S.Matrix(
        [
            [5 * (p + h) - 3 * (q + r), 4 * q - (6 + 2 * root) * r],
            [-4 * q + (6 - 2 * root) * r, 5 * (p - h) - 3 * (q + r)],
        ]
    )
    form = 5 * h * h - 5 * (p * p + q * q + r * r) + 6 * (p * q + q * r + r * p)
    assert S.expand(M.det() + 5 * form) == 0
    assert S.Matrix(list(M)).jacobian((p, q, r, h)).det().simplify() != 0
    f, g, i = S.symbols("F1 F2 F3")
    P1, P2, P3 = g + i - h, i + f - h, f + g - h
    s = P1 + P2 + P3
    assert S.expand(s + h - 2 * (f + P1)) == S.expand(s - h - 2 * (f - h + P1)) == 0
    assert S.expand(g * (g - h) - i * (i - h) - (g - i) * P1) == 0
    # Evaluate the linear forms on all nine marked points. Within each
    # block the same substitutions hold modulo the entire split factor.
    for u, v in combinations(range(1, 6), 2):
        if (u, v) == (4, 5):
            continue
        values = [int(j in (u, v)) - int(5 in (u, v)) for j in range(1, 5)]
        F, G, I, H = values
        pt = (G + I - H, I + F - H, F + G - H, H)
        assert pt in points or tuple(-z for z in pt) in points
        assert form.subs(dict(zip((p, q, r, h), pt))) == 0
        label = 10 * u + v
        if label == 23:
            assert F == H == 0 and G == I != 0
        elif label in (12, 13):
            assert H == 0 and F != 0 and sorted([G, I]) == [0, F]
        else:
            assert H != 0 and all(t in (0, H) for t in (F, G, I))
        subs = dict(zip((f, g, i, h), values))
        for y, zeros in [
            (f, [23, 15, 24, 34]),
            (f - h, [23, 14, 25, 35]),
            (P1, [24, 25, 34, 35]),
            (h, [23, 13, 12]),
            (s + h, [14, 24, 34]),
            (s - h, [15, 25, 35]),
            (f - P1, [13, 12, 24, 34]),
            (f - h - P1, [13, 12, 25, 35]),
        ]:
            if label in zeros:
                assert y.subs(subs) == 0
    # Identities used in passing from (42) and (43) to (44).
    X, Y, Z, U, V, W, N, K, L, a, b, u, v = S.symbols("X Y Z U V W N K L a b u v")
    # U,V,W,N denote the products at the other two indices.
    balance = K * Y * V - L * Z * W - 2 * h * X * U
    first = K * Y * (V + b * X * Y - v * U) - L * Z * (W + a * X * Z - u * U)
    second = K * Y * (2 * (V - b * X * Y) - L * Z * N) - L * Z * (
        2 * (W - a * X * Z) - K * Y * N
    )
    c1 = 2 * h * U - K * b * Y**2 + L * a * Z**2
    c2 = 4 * h * X - K * v * Y + L * u * Z
    assert S.expand(second - 2 * balance - 2 * X * c1) == 0
    assert S.expand(first - balance + X * c1 - U * c2) == 0
    print(
        "Quadric determinant, nine split substitutions and quartic proof identities verified."
    )


identities()
