"""Local algebra for the residue and sign rules. All equalities are exact."""

from pathlib import Path
from runpy import run_path

run_path(str(Path(__file__).resolve().with_name("limit.py")))
from sympy import Rational as F, symbols, factor, expand

h, E, p, k, l, c, t, m, z = symbols("h E p k l c t m z")


def check(x):
    assert factor(x) == 0, x


def tau(u, b):
    return u - b + b * b / u


A = h + 4 - E / 2
b = 7 * h - 2 - A
check(4 * A + 7 * b / 2 - 24 * h - (h - 5 - E / 4))
check(tau(p, 1) - (p - 1 + 4) + 4 - 1 / p)
check((p - m) - (p - m + 4 * m) + 4 * m)
check((p - m - 1) - (p - m - 1 + 3 * (m + 1) + m - 1) + 4 * m + 2)
check(tau(p, 1) - (3 + p - 1 + 1 / p - 1) + 2)
check(tau(k + l, l) - (2 * k + 2 * l - k * l / (k + l)) + k + l)
for i, j, a in [(1, 1, 0), (2, 2, 0), (2, 1, F(7, 6)), (3, 1, F(9, 4)), (3, 2, F(6, 5))]:
    check(tau(F(i + j), F(j)) - (2 * i + 3 * j) + F(7 * j, 2) + a)
    assert a >= F(2 * (i - j), 3)
for extras, correction in [(2, 2), (3, 3), (3, 2)]:
    assert correction >= F(2 * extras, 3)
check(-E / 4 + 2 * E / 3 - F(5, 12) * E)
print(
    "Residue differences (46)-(47): singleton, exceptional, triple, two pairs, five pair types."
)
# The six entries of the cubic power sum for the two configurations.
for vals in [(0, 0, 0, 0, 1), (0, 0, 0, 1, 1 / p)]:
    v = [3 * p * a - 1 - p for a in vals]
    S = sum(x**3 for x in v) - sum(v) ** 3
    I = 9 * p * (1 + p) - 2 * (p + 1) ** 3
    den = 10 * S + 33 * I
    d = 2 * p * p + 15 * p + 42 if vals[3] == 0 else (2 * p + 1) * (p + 2)
    check(den - 27 * (p + 1) * d)
    check(I / den + (p - 2) * (2 * p - 1) / (27 * d))
check(2 * p * p + 15 * p + 42 - 2 * (p + F(15, 4)) ** 2 - F(111, 8))
# At p=-z<0 the numerator of s(0)-s(p) has positive coefficients.
check(
    (-F(1, 567))
    + (z + 2) * (2 * z + 1) / (27 * (2 * z * z - 15 * z + 42))
    - 40 * z * (z + 3) / (567 * (2 * z * z - 15 * z + 42))
)
check(10 * 12 + 33 * (-2) - 54)
I = 2 * c**3 - 9 * c * t
Psi = 10 * (5 * c**3 + (-5 * c) ** 3) + 33 * I
check(I / Psi - (2 * c * c - 9 * t) / (-1134 * c * c - 297 * t))
check(I / Psi + F(1, 27) - (40 * c * c + 20 * t) / (1134 * c * c + 297 * t))
print(
    "Leading signs (51), values (52), and strict inequalities at S and a rising zero (53)."
)
