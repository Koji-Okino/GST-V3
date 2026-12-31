"""Check the H-chart reconstruction over the integers and rational functions."""

import limit
from collections import Counter
from itertools import product
from math import gcd
from sympy import symbols, expand, Poly, cancel, Matrix


blocks = dict(zip("ABFGHIJKLMNO", "1 2 12 13 14 15 23 24 25 34 35 45".split()))
rows = [
    v
    for v in product(range(-2, 3), repeat=5)
    if sum(v) == 0 and gcd(*v) == 1 and v > tuple(-q for q in v)
]
assert len(rows) == 165


def block(i, c):
    return sum(rows[i][int(t) - 1] for t in blocks[c])


def invisible(i):
    return "".join(c for c in blocks if c != "H" and block(i, c) == 0)


def sgn(t):
    return (t > 0) - (t < 0)


def test(i):
    w = "MagKB"
    h = block(i, "H")
    V = invisible(i)
    e = 9 - sum(1 + (c in "FIJLNO") for c in V) - 2 * (h == 0)
    tests = [("-", (-1) ** e)] if h else []
    for j, c in enumerate(w):
        if c.upper() in V:
            continue
        sign = (1 if c.islower() else -1) * sgn(block(i, c.upper()))
        sign *= (-1) ** sum(d.upper() in V for d in w[j + 1 :])
        if h:
            sign *= sgn(h)
        tests.append((c.upper(), sign))
    if h:
        tests.append(("+", 1))
    return V, h, e, tests


expected = {
    0: ("ABFGJO", 1, 0),
    2: ("ABFILM", -1, 0),
    3: ("ABFKN", 0, 0),
    11: ("AJKNO", -1, 1),
    12: ("AIJO", 0, 0),
    13: ("AJLMO", 1, 1),
    55: ("FGLN", 1, 2),
    61: ("FIKO", 2, 2),
    65: ("FIJN", 1, 1),
    76: ("BGKLO", 1, 2),
    80: ("BJLN", 0, 0),
}
assert all(test(i)[:3] == data for i, data in expected.items())
assert rows[59] == (1, -1, 0, -1, 1) and rows[91] == (1, 1, -2, 1, -1)
assert test(59) == ("FLO", 0, 1, [(c, 1) for c in "MAGKB"])
V, h, e, tests = test(91)
assert (V, h, e) == ("ILO", 2, 3)
assert [s for _, s in tests[1:-1]] == [1, 1, -1, -1, -1]
assert [u + v for (u, s), (v, t) in zip(tests, tests[1:]) if s != t] == [
    "-M", "AG", "B+"
]
print("Row 59 is positive at all five finite marks. Row 91 has gaps -M, AG, B+.")


Y = symbols("Y1:6")


def P(i):
    return sum(q * y for q, y in zip(rows[i], Y))


def check(terms, common, remaining):
    assert not expand(sum(c * P(i) * P(j) for c, i, j in terms))
    for (_, i, j), tail in zip(terms, remaining):
        assert Counter(invisible(i) + invisible(j)) == Counter(common + tail)


check([(1, 65, 76), (-1, 61, 80), (-1, 2, 11)], "BFIJKLNO", ["G", "", "AAM"])
check([(1, 13, 61), (-1, 0, 91), (-1, 12, 59)], "AFIJLOO", ["KM", "BG", ""])
assert [block(i, "N") for i in (13, 61, 12, 59)] == [-2, -1, -1, 1]
assert "N" not in "AFIJLOO"
print("Both product identities, their common factors and the N divisor check.")

X, a, g, k, b, u, m, n, y, z, r, d, E = symbols("X a g k b u m n y z r d E")
T = 2 * a - g - u + y + z
S = X * (X - a) ** 2 * (X - y) - (X - g) * (X - u) * (X + z) * (X - T)
q = Poly(S, X)
assert q.degree() == 2
assert not expand(q.nth(2) - (z * T + (a - u) ** 2 + (2 * a - u - g) * (y - g)))
assert not expand(S.subs(X, 0) - g * u * z * T)
assert not expand(S.subs(X, g) + g * (g - a) ** 2 * (y - g))
print("Quadratic coefficient and evaluations at 0 and g agree.")

f = X * (k - X) * (r - X) * (X - m) * (n - X)
fg, fb = f.subs(X, g), f.subs(X, b)
num = (b - X) * fg + (X - g) * fb
assert not expand(num.subs(X, g) - (b - g) * fg)
assert not expand(num.subs(X, b) - (b - g) * fb)
comparison = (k - g) * (r - g) * (g - m) * (n - g) - (b - k) * (r - b) * (b - m) * (b - n)
assert not expand(num.subs(X, 0) - g * b * comparison)
assert not expand(f + X * (X - k) * (X - r) * (X - m) * (X - n))
print("Quintic, secant interpolation and strict intercept test agree.")

# Eliminate hidden values at M in the triangular order of [4, (27)].
assert block(59, "M") == -block(0, "M") == -1
F0 = symbols("F0")
I0 = g * b * F0 / E
N0 = 2 * g * b * F0 / (k * y)
O0 = 2 * u * F0 * I0 / (a * k * y)
L0 = a * g * F0 * O0 / (d * N0)
J0 = 2 * k * m * n * I0 / (a * b * g)
j0 = a * b * g * J0 / L0
assert not cancel(j0 - 2 * k * b * d * m * n / (u * F0))
assert not cancel(I0 - k * b**2 * g * d * m * n / (u * E * j0 / 2))
print("The intercept determines I(0) and J(0).")

# The known part of each sum includes finite real marks and residual roots.
x, t = symbols("x t")
marks = dict(zip("MAGKB", (0, a, g, k, b)))
residual = {0: 0, 2: 0, 11: y, 13: r, 55: x - t, 61: m + n, 65: u}
ids = list(residual)
rhs = Matrix([
    -residual[i] - sum(marks.get(c, 0) for c in invisible(i)) for i in ids
])
A = Matrix([[int(c in invisible(i)) for c in "FIJLNO"] + [-1] for i in ids])
assert A.det() == 1
solution = A.inv() * rhs
assert not expand(solution[2] - (a + b + k - r - u + y))
assert not expand(solution[1] - (2 * a + 2 * b + g - m - n - r - u + y))
print("Sum system rows", *ids, "determinant", A.det(), "and both root sums agree.")

assert not expand(P(55) - P(65) + 2 * P(3))
for i, tail in [(55, "GL"), (65, "IJ"), (3, "ABK")]:
    assert Counter(invisible(i)) == Counter("FN" + tail)
basis = [0, 2, 12, 80]
B = Matrix([rows[i][:4] for i in basis])
assert B.det() == 1
print("Row 55 identity agrees. Contrast basis rows", *basis, "determinant", B.det())
