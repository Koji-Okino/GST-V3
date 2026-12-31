"""Quadratic X and quartic W: degree patterns, case B=0, masks and fields."""

import limit
from itertools import permutations, product, combinations
from collections import Counter
from pathlib import Path
import sympy as s


def allowed(y):
    d = [a - 2 for a in y]
    return all(abs(sum(d) - 2 * x) <= 1 for x in d)


patterns = {v for v in product(range(5), repeat=3) if allowed(v)}


def canonical(v):
    return min(tuple(sorted(v)), tuple(sorted(4 - a for a in v)))


assert len(patterns) == 9
assert {canonical(v) for v in patterns} == {(2, 2, 2), (1, 2, 2), (1, 1, 1)}
for v in patterns:
    if canonical(v) == (1, 1, 1):
        y = tuple(4 - a for a in v) if v[0] == 1 else v
        assert all(4 + y[i - 1] + y[i - 2] == 10 for i in range(3))
print(
    "Nine degree patterns. Three orbits. The constant cubic pattern forces degree ten."
)

r, p, q, t, g = s.symbols("r p q t g")
A = r * r - 1
B = r * r - 6 * r + 1
x = p - q
e = p + q - 6
E = 2 * A * e + B * x
P = B * E + A * A * x
assert s.expand(s.Matrix([P, E]).jacobian([p, q]).det() - 4 * A**3) == 0
alt = (3 - r) / (1 - 3 * r)
scale = s.cancel(A.subs(r, alt) / A)
assert s.cancel(scale + 8 / (1 - 3 * r) ** 2) == 0
assert s.cancel(B.subs(r, alt) - B * scale) == 0
Q = 19 * r**4 + 108 * r**3 - 78 * r**2 + 108 * r + 19
assert s.gcd(B, Q) == 1
assert (
    s.gcd(
        B,
        r
        * A
        * (r - 3)
        * (3 * r - 1)
        * (r * r - r + 1)
        * (7 * r * r - 2 * r + 7)
        * (3 * r * r - 2 * r + 3),
    )
    == 1
)
assert s.resultant(Q, g * B - A, r) == s.expand(2**12 * (361 * g**4 - 46 * g * g - 11))
assert s.Poly(361 * g**4 - 46 * g * g - 11, g).is_irreducible
assert s.resultant(Q, t * B**2 - A**2, r) == s.expand(
    2**24 * (361 * t * t - 46 * t - 11) ** 2
)
assert s.Poly(361 * t * t - 46 * t - 11, t).is_irreducible
print("Jacobian 4A^3, mixed change of ratio, B=0 excluded, invariant degrees 4 and 2.")

letters = "12345"
labels = list(letters) + ["".join(z) for z in combinations(letters, 2)]
w = "000000223221222"
positions = [v for v, d in zip(labels, w) if int(d) >= 2]
G = []
for perm in permutations(letters):
    sub = dict(zip(letters, perm))
    act = {v: "".join(sorted(sub[h] for h in v)) for v in labels}
    if all(w[labels.index(act[v])] == d for v, d in zip(labels, w)):
        G.append([positions.index(act[v]) for v in positions])
assert len(G) == 2


def orbit(m):
    return {sum(((m >> i) & 1) << j for i, j in enumerate(tr)) for tr in G}


assert orbit(1) == {1, 2} and orbit(60) == {60}
maskset = set()
for line in (
    (Path(__file__).resolve().parents[1] / "data" / "allocations152.txt")
    .read_text("ascii")
    .splitlines()
):
    profile, mask, _, keep = line.split()
    if profile == w and keep == "1" and mask != "255":
        maskset.add(int(mask))
assert len(maskset) == 199 and orbit(1) | orbit(60) <= maskset
assert all(orbit(m) <= maskset for m in maskset)
print(
    "Old asymmetric masks and orbits",
    len(maskset),
    len({min(orbit(m)) for m in maskset}),
)
print(
    "Retained real masks", sorted(orbit(1) | orbit(60)), "in two orbits. None over Q."
)
