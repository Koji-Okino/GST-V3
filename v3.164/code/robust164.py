"""Rigidity under deletion and optimal integer observation budgets."""

import limit
from collections import Counter
from itertools import combinations, permutations
from pathlib import Path

names = list("12345") + ["".join(a) for a in combinations("12345", 2)]
size = 1 << len(names)
full = size - 1
pairs = full ^ 31
actions = [
    tuple(names.index("".join(sorted(p[int(i) - 1] for i in s))) for s in names)
    for p in permutations("12345")
]
assert len(set(actions)) == 120


def orbit(row):
    idx = [names.index(x) for x in row.split()]
    return {sum(1 << p[i] for i in idx) for p in actions}


# Minimal rigid sets and maximal nonrigid sets, v3.162 (3) and (5).
small = (
    "1 12 13 23 24 25",
    "12 13 14 15 23 45",
    "1 2 12 13 14 15 34",
    "1 2 13 23 34 35 45",
    "1 12 13 14 15 23 24",
    "12 13 14 15 23 24 25",
    "1 2 3 4 15 25 35 45",
    "1 2 12 13 14 23 24 34",
)
large = (
    "1 2 3 4 5 12 13 14 23 24 35 45",
    "1 2 3 4 12 13 14 15",
    "1 12 13 14 15 23",
    "1 5 12 13 14 23 24 34",
    "5 12 13 14 15 23 24 34",
)
cores = set.union(*map(orbit, small))
blocks = [{full ^ m for m in orbit(row)} for row in large]
cuts = set.union(*blocks)
assert len(cores) == 270 and len(cuts) == 120
assert [len(a) for a in blocks] == [30, 20, 30, 20, 20]
assert [set((m & pairs).bit_count() for m in a) for a in blocks] == [
    {3}, {6}, {5}, {4}, {3}
]
assert blocks[0] == orbit("15 25 34")
assert blocks[4] == orbit("1 2 3 4 25 35 45")
assert all(any((c & e) == e for c in blocks[0]) for e in
           (1 << i | 1 << j for i, j in combinations(range(5, 15), 2)))

# Independently recover the deletion budget by removing each possible point.
# Also compute the least size of a subset attaining each depth 1, 2, 3.
depth = []
best = [[16] * size for _ in range(4)]
counts = Counter()
for m in range(size):
    smaller = [m ^ (1 << i) for i in range(15) if m >> i & 1]
    rigid = any(m & h == h for h in cores)
    d = 1 + min(depth[t] for t in smaller) if rigid else 0
    assert d == min((m & c).bit_count() for c in cuts)
    b = (m & pairs).bit_count()
    assert d == (max(1, b - 7) if rigid else 0)
    assert (d >= 2) == (b >= 9) and (d == 3) == (b == 10)
    depth.append(d)
    counts[m.bit_count(), d] += 1
    for j in range(1, d + 1):
        best[j][m] = min([m.bit_count()] + [best[j][t] for t in smaller])
        if j > 1:
            assert best[j][m] == 7 + j

assert Counter(depth) == {0: 24896, 1: 7520, 2: 320, 3: 32}
assert sum(best[1][m] > 6 and d > 0 for m, d in enumerate(depth)) == 410
print("Size and numbers at depths 0, 1, 2, 3")
for n in range(16):
    print(n, *(counts[n, j] for j in range(4)))
print("Totals", *(depth.count(j) for j in range(4)))

data = Path(__file__).resolve().parents[1] / "data"


def words(name):
    return {s.split()[0] for s in (data / (name + ".txt")).read_text().splitlines()}


profiles = words("allocations152")
removed = {"100000311321321", "110002011333111", "111102000223122"}
real = profiles - removed  # Excluded profiles through v3.163.
low = words("minimum163")
assert len(profiles) == 964 and len(real) == 961 and len(low) == 14 and low <= real
for rows, expected in [
    (profiles, (178, 510, 276)),
    (real, (177, 508, 276)),
    (low, (5, 7, 2)),
]:
    masks = [sum(1 << i for i, x in enumerate(w) if x != "0") for w in rows]
    assert all(best[1][m] == 6 for m in masks)
    assert Counter(depth[m] for m in masks) == dict(enumerate(expected, 1))
    print(len(rows), "profiles by depth 1, 2, 3:", *expected)

# The following averaging certificate holds for every edge e. For e=12,
# three triples have center 1 and vertex 2 on the isolated edge.
# The six triples with 12 as a path edge count 12 six times, each adjacent
# edge once and each disjoint edge twice. To weight the two endpoints equally in the
# combined certificate, use both choices of center.
triples = [tuple(i for i in range(5, 15) if c >> i & 1) for c in blocks[0]]
assert Counter(i for t in triples for i in t) == {i: 9 for i in range(5, 15)}
for e in range(5, 15):
    adj = {i for i in range(5, 15) if len(set(names[e]) & set(names[i])) == 1}
    paths = [t for t in triples if e in t and len(adj.intersection(t)) == 1]
    cross = [t for t in triples if set(t) <= adj]
    assert len(paths) == len(cross) == 6
    # Three times the six path triples plus the six crossing triples.
    coeff = Counter(i for t in 3 * paths + cross for i in t)
    assert coeff == {i: (18 if i == e else 6) for i in range(5, 15)}
print("Averaging certificate for X + 2 x_e >= 4 r verified on all ten edges.")

# Finite cross-check of optimality after the analytic reduction.
# Each cut counts at least three pairs. Adding one full set of pairs
# preserves feasibility when the required depth rises by three.
cut_indices = [[i for i in range(15) if m >> i & 1] for m in cuts]


def feasible(w, k):
    return all(sum(w[i] for i in c) >= k for c in cut_indices)


def normalized_design(r, kind):
    if kind == "missing":
        return (0,) * 5 + (0,) + (1,) * 9
    vertices = set("12"[:r])
    return (1, 0, 0, 0, 0) + tuple(
        len(vertices.intersection(name)) for name in names[5:]
    )


def translates(w):
    return {tuple(w[i] for i in p) for p in actions}


def vectors(total, n=10):
    if n == 1:
        yield (total,)
        return
    for v in range(total + 1):
        for x in vectors(total - v, n - 1):
            yield (v,) + x


# For r=1,2 and total <= 10q+4r+1, the proof gives x>=0 and X>=4r.
# First impose only the rows with exactly three omitted pair directions.
min_cuts = [c for c in cut_indices if sum(i >= 5 for i in c) == 3]
assert len(min_cuts) == 50
singletons = [(0,) * 5] + [tuple(int(i == j) for i in range(5)) for j in range(5)]
for r in (1, 2):
    solutions = set()
    tried = 0
    for X in (4 * r, 4 * r + 1):
        for x in vectors(X):
            if any(sum(x[i - 5] for i in t) < r for t in triples):
                continue
            for a in singletons if X == 4 * r else singletons[:1]:
                w = a + x
                tried += 1
                if all(sum(w[i] for i in c) >= r for c in min_cuts):
                    solutions.add(w)
    expected = translates(normalized_design(r, "star"))
    if r == 2:
        expected |= translates(normalized_design(r, "missing"))
    assert solutions == expected and len(solutions) == (5 if r == 1 else 30)
    for w in solutions:
        assert sum(w) == 4 * r + 1
        q0 = int(r == 1)
        assert feasible(w[:5] + tuple(i + q0 for i in w[5:]), 3 * q0 + r)
        if r == 1:
            assert not feasible(w, 1)
    print("Residue", r, "designs after path tests", tried, "optima", len(solutions))
assert feasible((0,) * 5 + (1,) * 10, 3)
assert counts[6, 1] == 75 and min(m.bit_count() for m in cores) == 6
print("Optimal counts: 75 for k=1, then 1, 5, 30 in residues 0, 1, 2.")
