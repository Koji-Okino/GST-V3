"""Exact arithmetic for the offset selection and the 18-column determinant."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from fractions import Fraction as F
from itertools import combinations
from math import comb

rho = F(5, 33)
sigma = 1 - rho
assert F(11, 72) - rho == F(1, 792) and F(11, 72) < F(17, 87)
tail = 8 * (1 - (3 - rho) / 4 - F(1, 6))
assert tail == F(32, 33) and 1 - F(7, 8) * tail == rho
assert max(F(1, 15), F(1, 8), sigma / 7) < rho
groups = tuple(range(8, 31, 2))
tests = pairs = 0
worst = 0
for size in range(2, len(groups) + 1):
    for subset in combinations(groups, size):
        upper = sigma * sum(F(1, a - 1) for a in subset) / (size - 1)
        if size == 2:
            if 30 in subset:
                assert upper <= F(48, 319) < rho
            if upper > rho:
                a, b = subset
                assert 8 <= a < b <= 28 and b >= 10
                assert sigma / (a - 1) <= F(4, 33)
                pairs += 1
        else:
            worst = max(worst, upper, sigma / 7)
            assert upper <= F(478, 3267) < rho
        tests += 1
assert tests == 4083 and pairs == 12 and worst == F(478, 3267)
print("Groups: subsets", tests, "possible pairs", pairs, "many-group bound", worst)
power = sum(range(8)) + sum(range(8, 18))
assert power == 153 and 8 * rho > 1
u = -8 * 18 + power
v = 7 * 18 - power
assert (u, v) == (9, -27)
height = 18 + (u - v) * (sigma / 7) + v * rho
first = [(j, 0) for j in range(12)] + [(j, 1) for j in range(6)]
others = [(j, k) for j in range(18) for k in (0, 1) if (j, k) not in first]
for delta in (rho, F(11, 72), F(1, 6)):
    assert max(j * delta + k for j, k in first) <= min(j * delta + k for j, k in others)
    assert sum(j * delta + k for j, k in first) == 81 * delta + 6
assert 81 * rho + 6 == height == F(201, 11)
print("Determinant: columns", len(first), "height", height, "threshold", rho)
# Recover the universal polynomial and check its derivative identically.
coeff = [sum(comb(17, j) * comb(17 - j, k - j) * (-1)**(k - j)
             for j in range(8, k + 1)) for k in range(18)]
assert coeff[17] == -comb(16, 7) and sum(coeff) == 1
assert all(k * coeff[k] == 8 * comb(17, 8) * comb(9, k - 8) * (-1)**(k - 8)
           for k in range(8, 18))
assert F(1, 17) < rho
print("Single factor: degree", len(coeff) - 1, "leading coefficient", coeff[-1])
