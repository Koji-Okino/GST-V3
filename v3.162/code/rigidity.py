"""Projective recognition of the split directions. Integer calculations only."""

import limit
from collections import Counter
from itertools import combinations, permutations
from math import gcd, prod
from pathlib import Path

labels = list("12345") + ["".join(x) for x in combinations("12345", 2)]
V = [tuple(int(i in s) - int("5" in s) for i in "1234") for s in labels]
U = tuple(range(15))


def mask(names):
    return sum(1 << labels.index(s) for s in names.split())


def normal(x):
    d = gcd(*x)
    if not d:
        return ()
    if next(v for v in x if v) < 0:
        d = -d
    return tuple(v // d for v in x)


def det3(a, b, c):
    return sum(
        a[i] * (b[(i + 1) % 3] * c[(i + 2) % 3] - b[(i + 2) % 3] * c[(i + 1) % 3])
        for i in range(3)
    )


def plane(rows):
    return tuple(
        (-1) ** i * det3(*(row[:i] + row[i + 1 :] for row in rows)) for i in range(4)
    )


def dot(u, v):
    return sum(x * y for x, y in zip(u, v))


def zeros(u):
    assert any(u)
    return sum(1 << i for i, x in enumerate(V) if not dot(u, x))


def det(a, b, c, d):
    return dot(a, plane((b, c, d)))


def action(p):
    return tuple(
        labels.index("".join(sorted(p[int(i) - 1] for i in s))) for s in labels
    )


actions = list(map(action, permutations("12345")))
assert len(set(actions)) == 120


def orbit(m):
    return {sum(1 << p[i] for i in U if (m >> i) & 1) for p in actions}


ind = {I for I in combinations(U, 4) if det(*(V[i] for i in I))}
frames = [F for F in combinations(U, 5) if all(I in ind for I in combinations(F, 4))]
assert len(frames) == 488
# The relabelling action on ordered projective frames is free.
ordered = {F for S in frames for F in permutations(S)}
reps = []
while ordered:
    F = next(iter(ordered))
    images = {tuple(p[i] for i in F) for p in actions}
    assert len(images) == 120 and images <= ordered
    reps.append(min(images))
    ordered -= images
assert len(reps) == 488


def coordinates(F):
    a, b, c, d, e = (V[i] for i in F)

    def cramer(x):
        return det(x, b, c, d), det(a, x, c, d), det(a, b, x, d), det(a, b, c, x)

    e0 = cramer(e)
    assert all(e0)
    scale = [prod(e0) // v for v in e0]
    result = [normal([z * h for z, h in zip(cramer(x), scale)]) for x in V]
    assert len(set(result)) == 15 and result[F[4]] == (1, 1, 1, 1)
    return result


targets = [set(coordinates(F)) for F in sorted(reps)]
assert len({frozenset(t) for t in targets}) == 488
print("Projective frames: 488 unordered, 58560 ordered, 488 relabelling orbits.")
cores = [
    "1 12 13 23 24 25",
    "12 13 14 15 23 45",
    "1 2 12 13 14 15 34",
    "1 2 13 23 34 35 45",
    "1 12 13 14 15 23 24",
    "12 13 14 15 23 24 25",
    "1 2 3 4 15 25 35 45",
    "1 2 12 13 14 23 24 34",
]
good = set()
for s in cores:
    I = [i for i in U if (mask(s) >> i) & 1]
    F = next(F for F in frames if set(F) <= set(I))
    coords = coordinates(F)
    source = {coords[i] for i in I}
    assert sum(source <= target for target in targets) == 1
    print("Unique target orbit", s, "frame", *(labels[i] for i in F))
    good.update(orbit(mask(s)))

# Check the two independent six-point tests against all input profiles.
small = {g for g in good if g.bit_count() == 6}
data = Path(__file__).resolve().parents[1] / "data"
words = {
    line.split()[0] for line in (data / "allocations152.txt").read_text().splitlines()
}
assert len(words) == 964


def number(w):
    m = sum(1 << i for i, x in enumerate(w) if x != "0")
    return sum(g & m == g for g in small)


numbers = list(map(number, words))
assert min(numbers) > 0
print("Six-point subsets per profile among 964: min, max", min(numbers), max(numbers))
minimum = [
    line.split()[0] for line in (data / "minimum161.txt").read_text().splitlines()
]
assert len(minimum) == 18 and set(minimum) <= words
print("Six-point subsets in minimum161 order", *map(number, minimum))

# The excluded triple and the four plane covers in the text.
M = mask("15 25 34")
forms = [
    (0, 0, 0, 1),
    (0, 0, 1, 0),
    (0, -1, 0, 1),
    (0, -1, 1, 0),
    (-1, 0, 0, 1),
    (-1, 0, 1, 0),
    (-1, 1, 0, 0),
    (-1, -1, 1, 1),
]
Z = [zeros(f) & ~M for f in forms]
for rows, label, excess in [("ABCD", "1", 2), ("ABEF", "2", 2), ("ABGH", "12", 1)]:
    for i, s in enumerate(labels):
        n = sum(Z[ord(t) - 65] >> i & 1 for t in rows)
        assert n == (0 if M >> i & 1 else 2 + excess * (label == s))
a, b, c, d, e, f, g, h = Z
assert h == mask("5 13 14 23 24")
assert (c & ~e) == mask("1 13 24") and (e & ~c) == mask("2 14 23")
assert (a | b) == ((1 << 15) - 1) ^ M ^ mask("5")
assert (a & b) == mask("1 2 12")
triples = orbit(M)
assert len(triples) == 30
P = {normal(plane(rows)) for rows in combinations(V, 3)} - {()}
assert len(P) == 45
pairs = {(x | y, x & y) for x, y in combinations(list(map(zeros, P)), 2) if x & y}
left = set()
counts = [0] * 4
for m in range(1 << 15):
    if any(m & t == 0 for t in triples):
        counts[0] += 1
    elif any(m & t == t for t in good):
        counts[1] += 1
    elif any(m & ~u == 0 and m & v for u, v in pairs):
        counts[2] += 1
    else:
        counts[3] += 1
        left.add(m)
assert counts == [24416, 7872, 420, 60]
print("All supports: missing triple, rigid subset, plane pair, final covers", *counts)
last = [
    ("1 2 3 14 24 34 45", [(1, 0, 0, 0), (0, 0, 0, 1), (0, 0, 1, 0), (1, -2, 1, -1)]),
    (
        "1 12 13 14 23 24 34",
        [(1, -1, -1, 1), (0, 1, -1, -1), (0, 1, 0, 0), (1, -1, 1, -1)],
    ),
    (
        "12 13 14 15 23 24 34",
        [(1, -1, -1, 1), (1, 0, 0, 0), (1, -1, 2, -1), (1, 1, -1, -1)],
    ),
]
for s, rows in last:
    m = mask(s)
    mult = [sum(zeros(r) >> i & 1 for r in rows) for i in U if m >> i & 1]
    assert sorted(mult) == [2] * 6 + [3]
    assert orbit(m) <= left
    left -= orbit(m)
    print("Final cover", s, "multiplicities", *mult)
assert not left

# The other side of the classification. Each matrix attains its exact overlap.
bad_types = [
    (
        "1 2 3 4 5 12 13 14 23 24 35 45",
        [(1, 0, 0, -1), (0, 1, 0, -1), (0, 0, 1, 0), (0, 0, 1, -1)],
    ),
    ("1 2 3 4 12 13 14 15", [(1, 0, 0, 0), (0, 1, 1, 0), (0, 1, 0, 1), (0, 0, 1, 1)]),
    (
        "1 12 13 14 15 23",
        [(-1, 1, -1, 0), (-1, 1, -1, 1), (0, 2, 0, -1), (0, 2, -2, 0)],
    ),
    (
        "1 5 12 13 14 23 24 34",
        [(1, -1, -1, 1), (0, 0, 0, 2), (0, -2, 0, 2), (0, 0, -2, 2)],
    ),
    (
        "5 12 13 14 15 23 24 34",
        [(-2, 0, 0, 0), (-1, -1, 1, 1), (-1, 1, -1, 1), (-1, 1, 1, -1)],
    ),
]
bad = set()
directions = set(map(normal, V))
for s, A in bad_types:
    assert det(*A)
    m = sum(
        1 << i for i, v in enumerate(V) if normal([dot(r, v) for r in A]) in directions
    )
    assert m == mask(s)
    bad.update(orbit(m))
print("Maximal nonrigid sets", len(bad), "minimal rigid sets", len(good))
assert len(bad) == 120
for family in (good, bad):
    assert all(not (x != y and (x & y) == x) for x in family for y in family)
rigid = {m for m in range(1 << 15) if any((m & t) == t for t in good)}
nonrigid = {m for m in range(1 << 15) if any((m & ~t) == 0 for t in bad)}
assert not (rigid & nonrigid) and (len(rigid), len(nonrigid)) == (7872, 24896)
print("Exact classification of 32768 supports: 7872 rigid, 24896 nonrigid.")


def distances(w):
    support = sum(1 << i for i, c in enumerate(w) if c != "0")
    return min((support & ~t).bit_count() for t in bad), min(
        sum(int(c) for i, c in enumerate(w) if not (t >> i) & 1) for t in bad
    )


for group in [words, minimum]:
    print(
        "Profile count by minimum erasures, unweighted and weighted",
        sorted(Counter(map(distances, group)).items()),
    )
print("Minimum erasures in minimum161 order", *map(distances, minimum))
assert (min(numbers), max(numbers)) == (4, 75)
assert Counter(map(distances, minimum)) == {(1, 2): 4, (1, 3): 1, (2, 3): 11, (3, 4): 2}
assert all(distances(w)[0] >= 2 for w in minimum if w.startswith("00000"))
assert len(good) == 270
