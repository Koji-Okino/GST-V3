"""Additional calculation of (2)-(20) over polynomial rings with Python integers.

Only the certificate is read.  The test lists, linear systems and Gram
calculations do not import either of the two primary real checkers.
"""

import limit
from pathlib import Path
import os

os.environ["SYMPY_GROUND_TYPES"] = "python"
import itertools as it
from math import prod, gcd
import json
from sympy.polys.rings import ring
from sympy import ZZ, Matrix
from collections import Counter
from sympy.external.gmpy import GROUND_TYPES

assert GROUND_TYPES == "python"

# First ring: 10 ordinary coordinates, 7 products, and W, U, V, Y.
R, *X = ring("x0:33", ZZ)
b, m, a, *_ = X
marks = (R.zero, b, m, a)
D1 = (24, 2, 34, 1)
D2 = (12, 14, 15, 23, 25, 35, 45)
S = X[3:10]
P = X[10:17]
z1, z2, z3, z4 = [X[17 + 4 * j : 21 + 4 * j] for j in range(4)]
A = [None, [b, m - b, a - m], [4 * p - s * s for s, p in zip(S, P)], [], []]
B = [None] + [[] for _ in range(4)]
rows = Counter()


def add(L, j, f):
    if j < 4:
        _, f = f.primitive()
        if f in L[j]:
            return
    L[j].append(f)


cnt = 0
for v in it.product(range(-2, 3), repeat=5):
    if sum(v) or gcd(*v) != 1 or next(c for c in v if c) < 0:
        continue
    num = cnt
    cnt += 1

    def block(ij):
        return sum(v[int(i) - 1] for i in str(ij))

    h = block(13)
    left = [j for j, t in enumerate(D1) if block(t) == 0]
    pairs = [j for j, t in enumerate(D2) if block(t) == 0]
    n = 9 - len(left) - 2 * len(pairs)
    rows[n] += 1
    if n > 4:
        continue

    # Put D = 1 - denom and use 1 + D + D^2 + D^3 + D^4 modulo z^5.
    def conv(U, V):
        return [sum(U[t] * V[j - t] for t in range(0, j + 1)) for j in range(5)]

    one = [R.one, R.zero, R.zero, R.zero, R.zero]
    denom = one
    for i in left:
        denom = conv(denom, [R.one, marks[i], R.zero, R.zero, R.zero])
    for i in pairs:
        denom = conv(denom, [R.one, S[i], P[i], R.zero, R.zero])
    D = [u - vv for u, vv in zip(one, denom)]
    inv = one
    for j in range(4):
        inv = conv(D, inv)
        inv[0] += 1
    assert conv(denom, inv) == one
    q = conv(
        [
            R(h),
            *(
                sum(f * t for f, t in zip(vec, v[:4], strict=True))
                for vec in [z1, z2, z3, z4]
            ),
        ],
        inv,
    )
    for j in range(n + 1, 5):
        if q[j]:
            add(B, j, q[j] if j == 4 or h > 0 else -q[j])

    def value(x):
        return sum(
            (-1) ** k * g * (x ** (n - k) if k < n else R.one)
            for k, g in enumerate(q[: n + 1])
        )

    vis = {}
    for i, t in enumerate(D1):
        if i in left:
            continue
        sign = (-1, -1, 1, -1)[i] * block(t) * prod(i - u for u in left) * (-1)
        vis[i] = 1 if sign > 0 else -1
        if (
            n == 0
            or n == 1
            and i
            not in {0: (0,), 11: (1,), 13: (1,), 59: (1, 2), 65: (2, 3), 84: (0, 3)}[
                num
            ]
        ):
            continue
        add(A, n, vis[i] * value(marks[i]))
    if num in [55, 59, 61]:
        print(num, v, n, h, vis, [D2[k] for k in pairs])
    if num == 55:
        assert vis == {0: -1, 1: -1, 2: 1, 3: 1}
        for i, j in [(0, 2), (1, 3)]:
            sec = (value(marks[i]) - value(marks[j])).exquo(marks[i] - marks[j])
            add(A, 2, sec)
    if num == 61:
        assert vis == {1: -1, 2: -1, 3: 1} and h == 1
        add(A, 1, b + a - q[1])
        add(A, 2, q[1] ** 2 - 4 * q[2])
        add(A, 2, q[1] ** 2 - 4 * q[2] - (m - b) ** 2)
assert cnt == 165 and [rows[i] for i in range(5)] == [4, 6, 7, 12, 15]
print("Contrasts", cnt, "counts through degree 4", [rows[i] for i in range(5)])


def lens():
    return [len(x[j]) for j in range(1, 5) for x in (A, B)]


print("Initial counts", lens())
assert lens() == [13, 4, 28, 10, 40, 17, 45, 29]
# Second ring: substitute (2 x, 4 o) to keep all coefficients integral.
# Set the variables being solved for to zero in the right hand sides.
# Before substituting, verify each equation is affine in the unknowns.
T, *Z = ring("z0:11", ZZ)
mapping = {j: 2 * Z[j] for j in range(10)}
mapping[16] = 4 * Z[10]


def evaluate(f):
    return sum(
        (
            c * prod(mapping.get(i, T.zero) ** e for i, e in enumerate(mon) if e)
            for mon, c in f.items()
        ),
        T.zero,
    )


for j, (ii, jj) in enumerate(
    [
        (range(4), range(17, 21)),
        (range(10), [*range(21, 25), *range(10, 16)]),
        ([0, 1, 3, 7], range(25, 29)),
        ([0, 1, 3, 9], range(29, 33)),
    ],
    1,
):
    eq = [B[j][u] for u in ii]
    M = Matrix([[int(f.coeff(X[k])) for k in jj] for f in eq])
    assert M.det() == [1, -2, 1, 1][j - 1]
    print("Pivot", j, "det", M.det())
    for f in eq:
        assert all(
            sum(e[k] for k in jj) == sum(e) == 1 or not any(e[k] for k in jj) for e in f
        )
        assert all(
            all(i in mapping or i in jj for i, v in enumerate(e) if v) for e in f
        )
    mat = -M.inv()
    assert all((2 * v).is_Integer for v in mat)
    res = [evaluate(f) for f in eq]
    for u, k in enumerate(jj):
        ar = sum(int(2 * mat[u, i]) * f for i, f in enumerate(res))
        mapping[k] = ar.exquo(T(2))
    assert not any(evaluate(f) for f in eq)
assert len(mapping) == 33
for L in (A, B):
    for j in range(1, 5):
        L[j] = list(filter(bool, map(evaluate, L[j])))
        for f in L[j]:
            assert all(sum(e) + e[-1] == j for e in f)
            ray = f.coeff(Z[2] ** j)
            assert ray >= 0 if L is A else ray == 0
print("Ray OK", lens())
assert lens() == [13, 0, 28, 0, 40, 13, 45, 25]


# Unshifted and shifted tests via fraction-free elimination
def exact_divide(x, y):
    q, r = divmod(x, y)
    assert not r
    return q


data = json.loads(
    (Path(__file__).resolve().parents[1] / "data/quartic140.json").read_bytes()
)
G, H, w, c = [data[k] for k in ("G", "H", "w", "c")]
assert len(G) == 55 and len(H) == 7 and all(len(M) == 10 for M in H)
assert len(w) == 5339 and len(c) == 155 and all(type(x) == int for x in c)
assert all(type(x) == int and x >= 0 for x in w)
assert sum(x > 0 for x in w) == 4967
print("Positive weights", sum(x > 0 for x in w), "of", len(w))
for shift in [0, 10**8]:
    n = 0
    for M in [G] + H:
        assert all(len(row) == len(M) for row in M)
        assert M == list(map(list, zip(*M))) and all(
            type(x) == int for r in M for x in r
        )
        mat = [
            [x - shift * (i == j) for j, x in enumerate(row)] for i, row in enumerate(M)
        ]
        d = 1
        while mat:
            r = mat[0]
            assert r[0] > 0
            mat = [
                [exact_divide(s[j] * r[0] - s[0] * r[j], d) for j in range(1, len(r))]
                for s in mat[1:]
            ]
            d = r[0]
            n += 1
    assert n == 125
    print("Positive leading minors for shift", shift, n)
xx = [mapping[i] for i in range(10)]
yy = [xx[i] * xx[j] for i in range(10) for j in range(i, 10) if (i, j) != (2, 2)] + [
    mapping[16]
]


def gram(v, M):
    return sum(
        p * sum(t * q for t, q in zip(row, v, strict=True))
        for p, row in zip(v, M, strict=True)
    )


f = gram(yy, G)
f += sum(d * gram(xx, M) for d, M in zip(A[2][:7], H, strict=True))


def all_terms():
    for js in it.combinations_with_replacement(A[1], 4):
        yield prod(js)
    for js in it.combinations_with_replacement(A[1], 2):
        for k in A[2]:
            yield prod(js) * k
    for u, v in it.combinations_with_replacement(A[2], 2):
        yield u * v
    for u, v in it.product(A[1], A[3]):
        yield u * v
    yield from A[4]


for t, g in zip(w, all_terms(), strict=True):
    f += t * g
for t, g in zip(c, [u * v for u, v in it.product(xx, B[3])] + B[4], strict=True):
    f += t * g
print("Nonzero residual coefficients", len(f))
assert f == 0
