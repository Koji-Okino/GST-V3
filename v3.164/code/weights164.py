"""Block errors, erasures and the heavy pair directions of the nonic profiles."""

import limit
from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations
from pathlib import Path

data = Path(__file__).resolve().parents[1] / "data"
labels = list("12345") + ["".join(t) for t in combinations("12345", 2)]
pairs = frozenset(range(5, 15))


def orbit(names):
    rows = set()
    for p in permutations("12345"):
        sub = dict(zip("12345", p))
        rows.add(frozenset(
            labels.index("".join(sorted(sub[i] for i in s)))
            for s in names.split()
        ))
    return rows


# Maximal nonrigid sets from v3.162, (5). Columns are split indices.
bad = [
    orbit(row) for row in (
        "1 2 3 4 5 12 13 14 23 24 35 45",
        "1 2 3 4 12 13 14 15",
        "1 12 13 14 15 23",
        "1 5 12 13 14 23 24 34",
        "5 12 13 14 15 23 24 34",
    )
]
assert list(map(len, bad)) == [30, 20, 30, 20, 20]
assert len(set.union(*bad)) == 120
complements = [
    [tuple(sorted(set(range(15)) - b)) for b in row] for row in bad
]


@lru_cache(None)
def costs(blocks):
    # Split the whole blocks between errors, rejections and known erasures.
    states = {(0, 0)}
    for w in blocks:
        states = states | {(x+w, y) for x, y in states} | {(x, y+w) for x, y in states}
    total = sum(blocks)
    threshold = min(max(x, y) for x, y in states if x+y == total)

    def erased(e):
        return total - max(x+y for x, y in states if max(x, y) <= e)

    assert erased(0) == total
    assert erased(1) == total - min(2, blocks.count(1))
    return len(blocks), total, threshold, erased(1), erased(2), sum(w >= 2 for w in blocks)


def best(values):
    return tuple(map(min, zip(*values)))


def profile(word):
    w = tuple(map(int, word))
    assert len(w) == 15 and sum(w) == 18 and max(w) <= 3
    results = [best(
        costs(tuple(sorted(w[i] for i in c if w[i]))) for c in group
    ) for group in complements]
    distance, loss, tau, b1, b2, heavy = best(results)
    assert distance == results[0][0]
    assert loss == min(results[0][1], results[4][1])
    assert tau == min(results[0][2], results[4][2])
    assert b2 == 0 and (b1 == 0) == (tau == 1)
    assert 1 <= distance <= loss and (loss+1)//2 <= tau <= 2
    return distance, loss, tau, b1, heavy, int(results[0][1] > loss)


def words(name):
    return {line.split()[0] for line in (data / name).read_text(encoding="ascii").splitlines()}


initial = words("allocations152.txt")
excluded = {"100000311321321", "110002011333111", "111102000223122"}
current = initial - excluded
low = words("minimum163.txt")
assert low < current < initial
assert (len(initial), len(current), len(low)) == (964, 961, 14)
records = {w: profile(w) for w in initial}
tables = initial, current, low
print("delta Delta tau b(1) : initial current minimum")
joint = {
    (1,1,1,0): (11,11,0),
    (1,2,1,0): (32,32,0),
    (1,2,2,1): (15,14,0),
    (1,2,2,2): (60,60,4),
    (1,3,2,1): (25,25,0),
    (1,3,2,2): (35,35,1),
    (2,2,1,0): (187,186,0),
    (2,3,2,1): (117,116,0),
    (2,3,2,2): (203,203,7),
    (2,4,2,2): (2,2,0),
    (2,4,2,4): (1,1,0),
    (3,3,2,1): (198,198,0),
    (3,4,2,2): (78,78,2),
}
for i, group in enumerate(tables):
    counts = Counter(records[w][:4] for w in group)
    assert counts == Counter({row: frequencies[i] for row, frequencies in joint.items()})
    assert sum(records[w][5] for w in group) == [37,36,0][i]
    assert {w for w in group if records[w][3] == 4} == group & {"000002222222220"}
for key, values in joint.items():
    print(*key, ":", *values)

for j, field in enumerate(("delta", "Delta", "tau", "b(1)", "heavy distance")):
    print(field, [sorted(Counter(records[w][j] for w in t).items()) for t in tables])
assert all(Counter(records[w][4] for w in t) == {0: len(t)-134, 1:133, 2:1}
           for t in (initial, current))
assert {w for w in current if records[w][4] == 2} == {"000002222222220"}


# Pure pair directions. The only minimal rigid six in this stratum is
# a full star and a perfect matching on its four leaves.
six = orbit("12 13 14 15 23 45")
assert len(six) == 15


def rigid(t):
    return not any(t <= b for row in bad for b in row)


def graph_type(t):
    return tuple(sorted(Counter("".join(labels[i] for i in t)).values()))


assert max(len(b & pairs) for row in bad for b in row) == 7
types = Counter()
for c in combinations(pairs, 3):
    t = pairs - set(c)
    tp = graph_type(c)
    count6 = sum(core <= t for core in six)
    assert (rigid(t), count6) == {
        (2,2,2): (True, 0),       # triangle
        (1,1,2,2): (True, 1),     # path of length three
        (1,1,1,3): (False, 0),    # star
        (1,1,1,1,2): (False, 0),  # path and edge
    }[tp]
    types[tp] += 1
assert types == {(2,2,2):10, (1,1,2,2):60, (1,1,1,3):20, (1,1,1,1,2):30}
for c in combinations(pairs, 2):
    t = pairs - set(c)
    assert rigid(t) and sum(core <= t for core in six) == 2
    safe = sum(rigid(t-{i}) for i in t)
    assert safe == (4 if graph_type(c) == (1,1,1,1) else 5)
print("Seven pairs by omitted graph:", sorted(types.items()))
print("All 45 eight-pair sets contain two rigid sixes. Safe deletions: 4 or 5.")
omitted = Counter()
for w in sorted(low):
    t = {i for i, x in enumerate(w) if int(x) >= 2}
    assert t <= pairs and len(t) == 8 and rigid(t)
    tp = graph_type(pairs-t)
    omitted[tp] += 1
    print(w, *records[w][:4], sum(rigid(t-{i}) for i in t))
assert omitted == {(1,1,1,1):6, (1,1,2):8}
print("Minimum profiles: omitted edges disjoint 6, adjacent 8.")
