"""The H endpoint test. Row numbering starts at zero."""

import limit
from itertools import product
from math import gcd
from collections import Counter

blocks = dict(zip("ABFGHIJKLMNO", "1 2 12 13 14 15 23 24 25 34 35 45".split()))
rows = [
    v
    for v in product(range(-2, 3), repeat=5)
    if sum(v) == 0 and gcd(*v) == 1 and v > tuple(-c for c in v)
]
assert len(rows) == 165


def b(i, c):
    return sum(rows[i][int(j) - 1] for j in blocks[c])


w = "MagKB"
sgn = lambda a: (a > 0) - (a < 0)


def invisible(i):
    return "".join(c for c in blocks if not b(i, c))


def residual(i):
    h = b(i, "H")
    D = invisible(i)
    e = 9 - sum(1 + (c in "FHIJLNO") for c in D)
    if h == 0:
        return D, e, []
    tests = [("-", (-1) ** e)]
    for j, c in enumerate(w):
        if c.upper() in D:
            continue
        sign = (1 if c.islower() else -1) * sgn(h * b(i, c.upper()))
        sign *= (-1) ** sum(t.upper() in D for t in w[j + 1 :])
        tests.append((c.upper(), sign))
    tests.append(("+", 1))
    gaps = [i + j for (i, r), (j, s) in zip(tests, tests[1:]) if r * s < 0]
    assert e == len(gaps)
    return D, e, gaps


wanted = {
    0: ("ABFGJO", 0, []),
    12: ("AHIJO", 0, []),
    2: ("ABFILM", 0, []),
    11: ("AJKNO", 1, ["GB"]),
    13: ("AJLMO", 1, ["B+"]),
    55: ("FGLN", 2, ["-M", "AK"]),
    61: ("FIKO", 2, ["MA", "GB"]),
    65: ("FIJN", 1, ["MA"]),
    76: ("BGKLO", 2, ["-M", "A+"]),
    80: ("BHJLN", 0, []),
    95: ("GIJL", 2, ["-M", "B+"]),
}
for i, data in wanted.items():
    assert residual(i) == data, (i, residual(i))
for i, j, k in [
    (2, 61, 65),
    (13, 80, 95),
    (11, 61, 76),
    (2, 76, 80),
    (12, 0, 13),
    (11, 0, 12),
    (65, 11, 80),
]:
    assert tuple(x + y for x, y in zip(rows[i], rows[j])) == rows[k]
assert b(80, "M") == -b(0, "M") == -1
assert b(61, "M") == b(0, "M") == 1
print("Eleven factorizations and seven row relations agree.")


# A root sum is S minus the sum of its invisible slots. The slot M is zero.
def linear(terms):
    row = Counter()
    for i, c in terms.items():
        row["S"] += c
        for k in invisible(i):
            if k != "M":
                row[k] -= c
    return {k: a for k, a in row.items() if a}


# Identify the pure slot combinations by eliminating zero residuals.
for test, goal in [
    ({76: 1, 65: 1, 11: -1}, {"A": 2, "G": -1}),
    ({55: 1, 61: 1, 95: 1, 11: -1}, {"A": 3, "B": 2, "G": -2}),
]:
    vals = []
    for i in range(-5, 6):
        r = linear({**test, 0: i, 2: -sum(test.values()) - i})
        if r == goal:
            vals.append(i)
    assert len(vals) == 1
    print(
        "Root sum combination",
        test,
        "zero rows 0,2",
        vals[0],
        -sum(test.values()) - vals[0],
        goal,
    )

# P11*P55*P61*P95 / (P65*P76)^2 at zero.
comb = {11: 1, 55: 1, 61: 1, 95: 1, 65: -2, 76: -2}
balance = Counter()
for i, c in comb.items():
    for t in invisible(i):
        balance[t] += c
assert {k: n for k, n in balance.items() if n} == {"A": 1, "B": -2}
for t in "MH":
    assert all(b(i, t) for i in comb)
    assert b(11, t) * b(55, t) * b(61, t) * b(95, t) == -2 * (b(65, t) * b(76, t)) ** 2
print("The product ratio is -2 at both marks. Invisible factor quotient A/B^2.")

# The signs and factors of (18) and the cancellations in (26).
selected = {0: 1, 2: -1, 11: -1, 12: 0, 13: 1, 55: 1, 61: 2, 65: 1, 76: 1, 80: 0, 95: 1}
assert all(b(i, "H") == a for i, a in selected.items())


def reduced(i, common):
    a = Counter(invisible(i).replace("H", ""))
    c = Counter(common)
    assert c <= a
    return "".join(sorted((a - c).elements()))


for common, indices, quotients in [
    ("AJO", (0, 12, 13), ("BFG", "I", "LM")),
    ("AJO", (0, 12, 11), ("BFG", "I", "KN")),
    ("JN", (11, 80, 65), ("AKO", "BL", "FI")),
    ("KO", (11, 61, 76), ("AJN", "FI", "BGL")),
]:
    assert tuple(reduced(i, common) for i in indices) == quotients
print("Leading coefficients at H and the four common-factor cancellations agree.")
