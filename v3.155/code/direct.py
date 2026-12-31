"""Read the integer matrices of (4) directly, without the eliminant code."""

import limit
from pathlib import Path
from itertools import combinations
import re
from functools import reduce
import sympy as S
from sympy.polys.rings import ring

tex = (Path(__file__).resolve().parents[1] / "paper.tex").read_text()
mats = re.findall(r"\\begin\{smallmatrix\}(.*?)\\end\{smallmatrix\}", tex)
assert len(mats) == 4
X = S.Symbol("X")
m = X**5 - 5 * X**4 + 12 * X**3 - 18 * X**2 + 9 * X + 9
K = S.QQ.alg_field_from_poly(S.Poly(m, X))
x = K.unit
V, v = ring("v", K)


def matrix(raw, scale):
    rows = [[int(a) for a in row.split("&")] for row in raw.split(r"\\")]
    assert len(rows) == 3 and all(len(row) == 5 for row in rows)
    return sum(
        v ** (2 - i) * (sum(x ** (4 - j) * c for j, c in enumerate(row)) / scale)
        for i, row in enumerate(rows)
    )


s, R, p, J = map(matrix, mats, [72, 54, 27, 27])
A = p * s
B = (v - x) * R
q = v * (v - 2)
assert A == (v - 1) * B + q
C, E = B - q, B + q
Y = q * A
Z = B * A
P = B * (B + (v - 1) * q)
assert Z**2 - P * Y == (v - 1) * Z * (P - Y)
assert P - Y == C * E
H = p * R * E * (v - 2) + J * Y
F = [J * P, H + J * Z, J * Y, V.zero, H]
T = [(a - b) * (b - c) * (c - a) for a, b, c in combinations(F, 3)]
G = lambda f: reduce(lambda a, b: a.gcd(b), f).monic()
assert G(F) == V.one and all(T) and len(T) == 10
assert [i + 1 for i, f in enumerate(F) if f.degree() == 9] == [2]
assert max(f.degree() for f in T) == 26
g = G(T)
assert g == (A * B * C * E * J * q).monic() and g.degree() == 17
assert g.gcd(g.diff(v)).degree() == 0
print(
    "Four matrices, ten products, primitive tuple, squarefree affine gcd of degree 17 and order one at infinity."
)
for place in [-1, 1]:
    signs = [S.sign(S.LC(a, X)) * place ** S.degree(a, X) for a in S.sturm(m, X)]
    changes = sum(a != b for a, b in zip(signs, signs[1:]))
    assert changes == (3 if place < 0 else 2)
    print("Sturm", place, signs, changes)
assert S.Poly(m, X, modulus=5).gcd(S.Poly(X**25 - X, X, modulus=5)).degree() == 0
assert S.Poly(m - (X**2 + 5) * (X**3 - 5 * X**2 - 6 * X - 6), X, modulus=13).is_zero
assert all(m.subs(X, i) % 13 for i in range(13))
print("Mod 5 and mod 13 confirmed.")
