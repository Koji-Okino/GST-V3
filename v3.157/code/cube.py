"""Exact algebra and counting checks for the cube criterion."""

import limit
from itertools import combinations, product
from math import prod
from sympy import Matrix, expand, symbols

U, V, W, T, a = symbols("U V W T a")
P = W * T
p = U * V * P
Q = (W**2 + (U**2 - V**2) * T**2) / 2
R = (W**2 - (U**2 - V**2) * T**2) / 2
D = (W**2 - (U + V) ** 2 * T**2) * (W**2 - (U - V) ** 2 * T**2) / 4
assert expand(Q**2 - D - U**2 * P**2) == expand(R**2 - D - V**2 * P**2) == 0
assert expand(Q**2 - R**2 - (U**2 - V**2) * P**2) == 0
assert (
    expand(
        4 * D - prod(W + i * U * T + j * V * T for i, j in product([-1, 1], repeat=2))
    )
    == 0
)
for i, j in product([-1, 1], repeat=2):
    root = -(i * U + j * V) * T
    assert (
        expand((V * Q + i * p).subs(W, root))
        == expand((U * R + j * p).subs(W, root))
        == 0
    )
for l, m, n in [(V, U, U + V), (U, U + V, V), (U + V, V, U)]:
    assert expand(m**2 - l**2).subs(*((U, -V) if n == U + V else (n, 0))) == 0
print(
    "Quartic product, two octic identities, four sign pairs and three contacts verified."
)

marks = {}
word = "220000222222011"
blocks = [(i,) for i in range(1, 6)] + list(combinations(range(1, 6), 2))
for b, h in zip(blocks, word):
    x, y, z, w = [int(i in b) for i in range(1, 5)]
    if 5 in b:
        x, y, z, w = [1 - i for i in (x, y, z, w)]
    s = x + y
    marks[b] = [s, x - y, 2 * z - s, 2 * w - s]
cube = sorted([m for m, h in zip(marks.values(), word) if h == "2"])
assert cube == [[1, *v] for v in product([-1, 1], repeat=3)]
assert marks[3, 5] == [2, 0, -2, 0] and marks[4, 5] == [2, 0, 0, -2]
M = Matrix([[r[i] * r[j] for r in cube] for i, j in combinations(range(4), 2)])
parity = Matrix([prod(r) for r in cube])
N = Matrix([[1] * 8]).col_join(M)
assert N.rank() == 7 and N * parity == Matrix.zeros(7, 1)
for k in [-1, 1]:
    A = Matrix([r for r in cube if prod(r) == k])
    assert A * A.T == 4 * Matrix.eye(4)
print(
    "Cube coordinates, endpoint values, moment rank seven and orthogonal parity classes verified."
)
