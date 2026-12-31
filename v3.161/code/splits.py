"""Enumerate forced products, including both residual linear forms."""

import limit
from itertools import combinations, permutations
from pathlib import Path
import sympy as s


def lab(u, v):
    return "".join(sorted(u + v))


chars = "12345"
tags = list(chars) + [lab(*z) for z in combinations(chars, 2)]
groups = ["1", "2 12", "3 13", "4 14", "5 15", "23 45", "24 35", "25 34"]
assert sorted(tags) == sorted(" ".join(groups).split())
groups = dict(zip("apbcdqRG", [f.split() for f in groups], strict=True))
for h in ["25", "35", "24", "34", "23", "45"]:
    i, j = h
    key = {
        "25": "abcG",
        "35": "acpR",
        "24": "abdR",
        "34": "adpG",
        "23": "acdq",
        "45": "abpq",
    }[h]
    assert {z for z in tags if (i in z) == (j in z)} == {
        z for f in key for z in groups[f]
    }
    for sizes in [(2, 2, 2, 2, 2, 2, 3, 3), (1, 3, 3, 3, 3, 1, 2, 2)]:
        ranks = dict(zip(groups, sizes, strict=True))
        assert sum(ranks[f] for f in key) == 9 - int(h in ("23", "45"))
    print(h, key, "remaining degree", int(h in ("23", "45")))
b, p, c, d, R, G, H, I, q, m, n, l, o = s.symbols("b p c d R G H I q m n l o")
f = m * b * G - n * p * R - H * d * q
g = l * b * R - o * p * G - H * c * q
h = m * c * G - l * d * R - I * p * q
assert (
    s.expand(
        m * G * g
        - l * R * f
        + H * q * h
        - p * (n * l * R**2 - m * o * G**2 - H * I * q**2)
    )
    == 0
)
print("Product identity verified before normalization.")
data = Path(__file__).resolve().parents[1] / "data"
words = sorted(
    {line.split()[0] for line in (data / "allocations152.txt").read_text().splitlines()}
)
assert len(words) == 964
frames = {}
for perm in permutations(chars):
    rep = perm[0] + "".join(sorted([lab(*perm[1:3]), lab(*perm[3:])]))
    image = dict(zip(chars, perm, strict=True))
    table = {z: tags.index("".join(sorted(image[i] for i in z))) for z in tags}
    slots = [[table[z] for z in block] for block in groups.values()]
    for w in words:
        a = int(w[slots[0][0]])
        if a not in (1, 2):
            continue
        sizes = [sum(int(w[i]) for i in r) for r in slots]
        if sizes in [[2] * 6 + [3, 3], [1, 3, 3, 3, 3, 1, 2, 2]]:
            frames.setdefault((w, rep, a), []).append("".join(perm))
assert all(
    len(orbit) == 8 and rep == min(orbit) for (w, rep, a), orbit in frames.items()
)
assert len(frames) == 116
rows = [line.split()[:3] for line in (data / "frames161.txt").read_text().splitlines()]
assert rows == [[w, r, str(a)] for w, r, a in sorted(frames)]
print("All 964 x 120 tests and 116 rows verified. Eight orders for each row.")
import sympy as s
from itertools import combinations

tags = list("12345") + ["".join(z) for z in combinations("12345", 2)]
weight = dict(zip(tags, map(int, "210001222011222")))
base = {}
for z, v in weight.items():
    if not v:
        continue
    coords = tuple(int(i in z) - int("1" in z) for i in "2453")
    H, X, Y, Z = coords
    if X == Y == Z == 0:
        assert z == "2"
        continue
    if max(X, Y, Z) <= 0:
        X, Y, Z = -X, -Y, -Z
    base.setdefault((X, Y, Z), []).append(z)
    nt = (X - Z) * (X + Z - Y)
    dt = (Y - Z) * (Y + Z - X)
    if z == "24":
        assert nt != 0 and dt == 0
    elif z == "25":
        assert nt == 0 and dt != 0
    else:
        assert not nt and not dt
print(base)
assert [
    sum(weight[u] for u in base[c])
    for c in [(1, 1, 0), (1, 0, 1), (0, 1, 1), (1, 1, 1)]
] == [4, 4, 4, 3]
for pair in ["24", "25", "23"]:
    marked = sorted(
        [z for z, v in weight.items() if v and (pair[0] in z) == (pair[1] in z)]
    )
    print(pair, marked, sum(weight[z] for z in marked))
A, B, C = s.symbols("A B C")
X, Y, Z = C * (A + B), B * (A + C), A * (B + C)
assert all(
    s.expand(z) == 0
    for z in [Y + Z - X - 2 * A * B, X + Z - Y - 2 * A * C, X + Y - Z - 2 * B * C]
)
assert (
    s.cancel((X - Z) * (X + Z - Y) / ((Y - Z) * (Y + Z - X)) - (C - A) / (B - A)) == 0
)
t, k, x = s.symbols("t k x")
a = (t - x) * (t - k * x)
n = t + k * k
b = s.cancel(((t - x) ** 2 * n + (t - k * x) ** 2 * (t - 1)) / (2 * t))
c = s.expand(((t - x) ** 2 * n - (t - k * x) ** 2 * (t - 1)) / 2)
g = s.expand(c.coeff(t, 2))
L = s.expand(a * a * n - t * b * b)
assert s.LC(L, t) == 1 and s.degree(L, t) == 4
assert s.cancel(g - (1 + k * k + 2 * x * k - 2 * x) / 2) == 0
assert s.expand(c * c + t * L - a * a * n) == 0
assert c.subs(t, 0) == k * a.subs(t, 0)
print("Projection and identities PASS")
