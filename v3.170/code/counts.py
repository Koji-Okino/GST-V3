"""Reconstruct the octic table and count masks over R and Q, with Burnside checks."""

import limit
from collections import Counter
from csv import DictReader
from itertools import combinations, permutations
from pathlib import Path

data = Path(__file__).resolve().parents[1] / "data"
vertices = "12345"
labels = list(vertices) + ["".join(p) for p in combinations(vertices, 2)]


def rows(stem):
    for line in (data / (stem + ".txt")).read_text(encoding="ascii").splitlines():
        yield line.split()


def key(pair):
    return "".join(sorted(pair))


def bits(word):
    return [i for i, d in enumerate(word) if d >= "2"]


def rho(m):
    return 18 - 2 * m.bit_count()


def encode(word, pairs):
    order = [labels[i] for i in bits(word)]
    return sum(1 << order.index(s) for s in pairs.split())


# The two inherited sign flags and the subsequent v3.152-v3.155 filters.
flags = {}
for word, m, s, t in rows("allocations152"):
    f = flags.setdefault(word, {})
    assert int(m) not in f and 0 <= int(t) <= int(s) <= 1
    f[int(m)] = int(s) + int(t)
assert len(flags) == 964 and sum(map(len, flags.values())) == 62232
prior = {
    "000002222222220": set(range(511)),
    "210001211333010": {16},
    "211001111003133": {6},
    "100000322310321": {32},
    "110002311210330": {0, 8, 16},
    "111001103113023": {3, 4, 8},
    "111101102103033": {6},
    "211001021032203": {39},
}
excluded = {
    "211001111003133",
    "110002311210330",
    "111001103113023",
    "111101102103033",
    "211001021032203",
}
real = {w: {m for m in flags[w] if flags[w][m] == 2} for w in flags}
for w, keep in prior.items():
    real[w] &= keep
rational = {w: real[w] for w in real if w not in excluded}

# Enumerate each stabilizer in S5. Keep repeated actions on the bits, since
# the action on masks need not be faithful. Check profile inequivalence too.
actions = []
for p in permutations(vertices):
    sub = dict(zip(vertices, p))
    actions.append(tuple(labels.index(key(sub[j] for j in s)) for s in labels))
assert len(set(actions)) == 120
canonical = set()
order, rep, fixes = {}, {}, {}
for w in flags:
    assert len(w) == 15 and set(w) <= set("0123") and sum(map(int, w)) == 18
    b = bits(w)
    assert set(flags[w]) == set(range(1 << len(b)))
    images = ["".join(w[i] for i in p) for p in actions]
    assert min(images) not in canonical
    canonical.add(min(images))
    group = [tuple(b.index(p[i]) for i in b) for p, v in zip(actions, images) if v == w]
    order[w] = len(group)
    rep[w], fixes[w] = {}, {}
    for m in flags[w]:
        orbit = [sum(((m >> i) & 1) << j for i, j in enumerate(g)) for g in group]
        assert all(flags[w][n] == flags[w][m] for n in orbit)
        rep[w][m] = min(orbit)
        fixes[w][m] = orbit.count(m)


def counts(w, masks):
    # Check closure and Burnside's lemma separately for every real multiplicity.
    assert all((m in masks) == (r in masks) for m, r in rep[w].items())
    sizes = Counter(rho(m) for m in masks)
    orbits = Counter(rho(m) for m in masks if rep[w][m] == m)
    fixed = Counter()
    for m in masks:
        fixed[rho(m)] += fixes[w][m]
    assert fixed == Counter({r: order[w] * n for r, n in orbits.items()})
    return sizes, orbits


def report(stage, table, expected):
    masks, orbits = Counter(), Counter()
    for w, values in table.items():
        assert values
        a, b = counts(w, values)
        masks.update(a)
        orbits.update(b)
    total = len(table), masks.total(), orbits.total()
    assert total == expected
    print(stage, "profiles, masks, orbits", *total)
    print("rho, masks, orbits", [(r, masks[r], orbits[r]) for r in sorted(masks)])


def minimum(table, stem="minimum153"):
    records = []
    for w, values in table.items():
        for m in sorted(values):
            if rho(m) != 2 or rep[w][m] != m:
                continue
            size = sum(rep[w][n] == m for n in values)
            degrees = list(map(int, w))
            for j, i in enumerate(bits(w)):
                degrees[i] -= 2 * ((m >> j) & 1)
            pairs = ",".join(f"{s}:{d}" for s, d in zip(labels, degrees) if d)
            records.append([w, str(m), str(size), pairs])
    records.sort()
    assert records == sorted(rows(stem))
    expected = {
        "minimum153": (28, 36, 29),
        "minimum158": (26, 26, 26),
        "minimum159": (24, 24, 24),
        "minimum160": (21, 21, 21),
        "minimum161": (18, 18, 18),
        "minimum162": (15, 15, 15),
        "minimum163": (14, 14, 14),
    }
    total = len({r[0] for r in records}), sum(int(r[2]) for r in records), len(records)
    assert total == expected[stem]
    if stem in (
        "minimum158",
        "minimum159",
        "minimum160",
        "minimum161",
        "minimum162",
        "minimum163",
    ):
        assert all(m == "255" and n == "1" for _, m, n, _ in records)
        assert [" ".join(r) for r in records] == (data / (stem + ".txt")).read_text(
            encoding="ascii"
        ).splitlines()
    return records


# A through F, with the two possible heights H/J = 0 or 1 at each mark.
marks = [(1, 1, 0), (1, 0, 1), (0, 1, 1), (1, 1, 1), (1, 0, 0), (0, 1, 0)]
weights = [4, 4, 4, 3, 1, 1]
for (x, y, z), value in zip(marks, [(0, 0)] * 4 + [(1, 0), (0, 1)]):
    assert ((x - z) * (x + z - y), (y - z) * (y + z - x)) == value
assert 2 * 8 - sum(weights[:4]) == 1
# Linear forms and their forced degree-eight factors.
for coeff, factors in [
    ((1, 1, -1), "BC"),
    ((1, -1, 1), "AC"),
    ((-1, 1, 1), "AB"),
    ((1, 0, -1), "BDF"),
    ((0, 1, -1), "CDE"),
]:
    zeros = [
        i for i, pt in enumerate(marks) if sum(a * b for a, b in zip(coeff, pt)) == 0
    ]
    assert "".join("ABCDEF"[i] for i in zeros) == factors
    assert sum(weights[i] for i in zeros) == 8


def normalize(w, i):
    # For center i, split labels are represented by a binary vector with
    # the base entry o set to zero. The i-coordinate then gives the height.
    d = dict(zip(labels, map(int, w)))
    assert i in vertices and d[i] == 1
    orders = []
    for x, y, z, o in permutations(vertices.replace(i, "")):
        pairs = [
            (x + y, z + o),
            (x + z, y + o),
            (y + z, x + o),
            (i + o, o),
            (x, i + x),
            (y, i + y),
        ]
        if [d[key(a)] + d[key(b)] for a, b in pairs] != weights:
            continue
        assert d[z] == d[key(i + z)] == 0
        orders.append((i + x + y + z + o, pairs))
    assert len(orders) == 2
    first, second = (item[0] for item in orders)
    assert second == i + first[2] + first[1] + first[3:]
    name, pairs = min(orders)
    _, x, y, z, o = name
    seen = set()
    for pt, pair in zip(marks, pairs):
        for h, s in enumerate(pair):
            seen.add(key(s))
            assert tuple(int((j in s) != (o in s)) for j in x + y + z + i) == (*pt, h)
    assert seen | {i, z, key(i + z)} == set(labels)
    # H, H-JX, H-JY, H-JZ, including all factors at infinity.
    heights = [
        sum(n for s, n in d.items() if (i in s) == (j in s)) for j in o + x + y + z
    ]
    for j in range(4):
        assert heights[j] == sum(
            d[key(pair[((0,) + pt)[j]])] for pt, pair in zip(marks, pairs)
        )
    assert max(heights) <= 9
    return name, [d[key(a)] for a, _ in pairs], heights


report("v3.155 R", real, (964, 54458, 43734))
report("v3.155 Q", rational, (959, 54449, 43725))
minimum(real)
pencils = list(rows("pencils152"))
assert len(pencils) == len({r[0] for r in pencils}) == 32
assert Counter(r[2] for r in pencils) == {"6": 6, "7": 1, "8": 25}
octics = {}
print(
    "word iXYZ0 h0(A..F) forced_degrees(H,H-JX,H-JY,H-JZ) masks orbits masks12 orbits12"
)
for w, i, degree, shape, k in pencils:
    if degree != "8":
        continue
    assert (shape, k) == ("444311", "2")
    name, zeros, heights = normalize(w, i)
    a, b = counts(w, real[w])
    octics[w] = {m for m in real[w] if rho(m) == 12}
    print(
        w, name, "".join(map(str, zeros)), *heights, a.total(), b.total(), a[12], b[12]
    )


def octic_summary(pending):
    hits = [w for w in pending if octics[w]]
    n = sum(len(octics[w]) for w in hits)
    q = sum(counts(w, octics[w])[1][12] for w in hits)
    print(
        "pending octics, profiles at rho=12, masks, orbits",
        len(pending),
        len(hits),
        n,
        q,
    )
    return len(pending), len(hits), n, q


assert octic_summary(octics) == (25, 23, 333, 255)
u, v, w = "100000131321321", "100000311321321", "210001121011323"
single = {s: m for s, m in octics.items() if len(m) == 1}
assert single == {u: {11}, v: {11}, w: {19}}
assert [encode(u, "14 23 34"), encode(v, "13 23 34"), encode(w, "1 14 45")] == [
    11,
    11,
    19,
]
assert encode(u, "34") == 8 and encode(w, "34") == 4

# Results of the three classifications, in the original split order.
updates = {u: {8}, v: set(), w: {0, 4, 19}}
for s, old_length in zip((u, v, w), (8, 8, 11)):
    assert len(real[s]) == old_length and order[s] == 1 and updates[s] <= real[s]
    print(
        s,
        "unique rho=12",
        *single[s],
        "prior",
        sorted(real[s]),
        "now",
        sorted(updates[s]),
    )
    if updates[s]:
        real[s] = updates[s]
    else:
        del real[s]
    del rational[s]
assert octic_summary(set(octics) - updates.keys()) == (22, 20, 330, 252)
report("v3.156 R", real, (963, 54435, 43711))
report("v3.156 Q", rational, (956, 54422, 43698))
minimum(real)
minimum(rational)
print("120 permutations, Burnside counts and all 29 minimum candidates verified")


def discard(w):
    assert w in octics and w in real and w in rational
    a, b = counts(w, real[w])
    print(
        "Excluded",
        w,
        "masks/orbits",
        a.total(),
        b.total(),
        "profile stabilizer",
        order[w],
    )
    del real[w], rational[w]
    updates[w] = set()


discard("110002011333111")
discard("111102000223122")
assert octic_summary(set(octics) - updates.keys()) == (20, 18, 311, 241)
report("v3.157 R", real, (961, 54376, 43675))
report("v3.157 Q", rational, (954, 54363, 43662))
minimum(real)
minimum(rational)
print("All 29 minimum candidates retained.")

word = "000002222222220"
contact_masks = {342, 299, 217, 186, 199, 309, 185, 214, 295, 341, 314, 203}
assert contact_masks <= real[word]
assert {0, 17} <= real[word]
assert {rho(m) for m in contact_masks} == {8}
assert encode(word, "12 23") == 17 and rho(17) == 14
assert real["220000222222011"] >= {255}
print(
    "Quadratic contact examples, two cubic examples and cube candidate found in the real table."
)
print(
    "Contact mask orbit representatives", sorted({rep[word][m] for m in contact_masks})
)

# v3.158 removes only the rho=2 masks of the cube and all-even profiles.
# Use fresh sets since some earlier rows are shared by R and Q.
cube, even = "220000222222011", "000002222222220"
minimum_cuts = {cube: {255}, even: {511 ^ (1 << j) for j in range(9)}}
for w, removed in minimum_cuts.items():
    assert {m for m in real[w] if rho(m) == 2} == removed
    assert rational[w] == real[w]
    a, b = counts(w, removed)
    assert (a.total(), b.total()) == ((1, 1) if w == cube else (9, 2))
    print("v3.158 rho=2 cut", w, "masks", sorted(removed), "orbits", b.total())
    for table in (real, rational):
        table[w] = table[w] - removed
        assert table[w] and all(rho(m) != 2 for m in table[w])
    a, b = counts(w, real[w])
    print("Retained in both tables", w, "masks/orbits", a.total(), b.total())

# The new octic has two real masks with no rational realization.
new_octic = "110002011131313"
assert new_octic in octics and new_octic not in updates
assert order[new_octic] == 1
assert real[new_octic] == rational[new_octic] == set(range(16))
assert encode(new_octic, "12 24 34 45") == 15
updates[new_octic] = {0, 15}
real[new_octic] = updates[new_octic]
del rational[new_octic]
assert sorted(rho(m) for m in real[new_octic]) == [10, 18]
print("v3.158 octic", new_octic, "R masks 0 15, Q none")
assert octic_summary(set(octics) - updates.keys()) == (19, 17, 307, 237)
report("v3.158 R", real, (961, 54352, 43658))
report("v3.158 Q", rational, (953, 54337, 43643))
remaining = minimum(real, "minimum158")
assert remaining == minimum(rational, "minimum158")
assert remaining == sorted(r for r in rows("minimum153") if r[0] not in minimum_cuts)
print("v3.158 rho=2 in R and Q: 26 profiles, 26 masks, 26 orbits, all mask 255.")
print(
    "Checked all 120 permutations, stabilizers and Burnside sums by real multiplicity."
)

patterns = Counter()
for profile, mask, size, splits in remaining:
    assert int(mask) == 255 and int(size) == 1 and len(bits(profile)) == 8
    odd = [tag for tag, w in zip(labels, profile) if int(w) % 2]
    assert len(odd) == 2 and splits == ",".join(tag + ":1" for tag in odd)
    patterns[tuple(profile.count(w) for w in "123")] += 1
assert patterns == {(2, 8, 0): 13, (1, 7, 1): 13}
print("Counts by linear, quadratic and cubic factors", sorted(patterns.items()))

distinct = "000002122322220"
new_cases = {
    even: ({0, 17, 128, 185}, set()),
    distinct: ({156, 106, 128, 64}, {156, 106}),
    "110000031232212": ({16}, set()),
    "110000013122223": ({1}, set()),
}
for w, (mr, mq) in new_cases.items():
    for name, table, keep in (("R", real, mr), ("Q", rational, mq)):
        assert keep <= table[w]
        allowed = {rep[w][m] for m in keep}
        print("orbit representatives", sorted(allowed))
        selected = {m for m in table[w] if rep[w][m] in allowed}
        a, b = counts(w, table[w] - selected)
        print(
            w,
            name,
            "stabilizer",
            order[w],
            "removed",
            a.total(),
            b.total(),
            "retained",
            len(selected),
            len(allowed),
            sorted(selected),
        )
        if selected:
            table[w] = selected
        else:
            del table[w]
    if w in octics:
        assert w not in updates and order[w] == 1
        updates[w] = mr
row = "000000223221222"
for table in (real, rational):
    assert {m for m in table[row] if rho(m) == 2} == {255}
    table[row] = table[row] - {255}
    assert {1, 60} <= table[row]
print(row, "R and Q, removed only mask 255")
assert octic_summary(set(octics) - updates.keys()) == (17, 17, 307, 237)
report("v3.159 R", real, (961, 53644, 43459))
report("v3.159 Q", rational, (950, 53603, 43437))
final = minimum(real, "minimum159")
assert (
    minimum(rational, "minimum159")
    == final
    == [t for t in remaining if t[0] not in (distinct, row)]
)
patterns = Counter(tuple(w.count(d) for d in "123") for w, *_ in final)
assert patterns == {(2, 8, 0): 13, (1, 7, 1): 11}
print("Minimum profiles by degree pattern", sorted(patterns.items()))

# v3.160. Inputs are the six field classifications.
# For every fully classified profile we close the masks under its stabilizer.

asym = "000000223221222"
first, second = "000002122320222", "000002232122220"
quintic = "200002222232100"
oct1, oct2 = "111002001123123", "111002001233112"
assert row == asym
assert encode(quintic, "13 25") == 132
masks = real[quintic]
assert len(masks) == 217 and rational[quintic] == masks
assert sorted(Counter(rho(m) for m in masks).items()) == [
    (2, 1),
    (4, 6),
    (6, 20),
    (8, 43),
    (10, 58),
    (12, 52),
    (14, 28),
    (16, 8),
    (18, 1),
]
assert {m for m in masks if m & 12 == 12}.isdisjoint({132})
assert sum(m & 12 == 12 for m in masks) == 56
assert encode(asym, "13") == 1 and encode(asym, "15 23 24 34") == 60
assert encode(first, "12") == 1
assert encode(second, "13 14 25") == 38 and encode(second, "12 14 35") == 133
assert encode(oct1, "25") == 4 and encode(oct1, "12 25 35 45") == 29
assert encode(oct2, "12 25") == 9


def orbit(w, m):
    return {n for n, b in rep[w].items() if b == rep[w][m]}


# The two masks of the second profile here belong to one orbit.
assert orbit(asym, 1) == {1, 2} and orbit(asym, 60) == {60}
assert orbit(second, 38) == orbit(second, 133) == {38, 133}
assert all(order[w] == 2 for w in (asym, second))
assert all(order[w] == 1 for w in (first, quintic, oct1, oct2))
assert {w for w in (asym, first, second, quintic, oct1, oct2) if w in octics} == {
    oct1,
    oct2,
}

# Entries: mask representatives,
# expected reductions in real masks, real orbits, rational masks, rational orbits.
cases160 = {
    asym: ({1, 60}, (196, 109, 199, 111)),
    first: ({0, 1}, (218, 218, 220, 220)),
    second: ({38, 133}, (231, 130, 233, 131)),
    quintic: ({132}, (216, 216, 217, 217)),
    oct1: ({0, 4, 29}, (13, 13, 16, 16)),
    oct2: ({0, 9}, (28, 28, 30, 30)),
}
totals = [0] * 4
print(
    "v3.160 profile, removed R masks/orbits and Q masks/orbits, retained R and Q masks"
)
for w, (seeds, expected) in cases160.items():
    assert real[w] == rational[w]
    keep_r = set().union(*(orbit(w, m) for m in seeds))
    keep_q = set()
    if w in octics:
        assert w not in updates
        updates[w] = keep_r
    reductions = []
    for table, keep in ((real, keep_r), (rational, keep_q)):
        assert keep <= table[w]
        a, b = counts(w, table[w] - keep)
        reductions.extend((a.total(), b.total()))
        if keep:
            table[w] = keep
        else:
            del table[w]
    assert tuple(reductions) == expected
    print(w, *reductions, len(keep_r), len(keep_q))
    print("Real masks and orbit minima", sorted((m, rep[w][m]) for m in keep_r))
    totals = [v + u for v, u in zip(totals, reductions)]
assert totals == [902, 714, 915, 725]
print("Total removals", *totals)
assert len(updates) == 10
pending = set(octics) - updates.keys()
assert octic_summary(pending) == (15, 15, 294, 224)
assert all(
    real[w] == rational[w] and {m for m in real[w] if rho(m) == 12} == octics[w]
    for w in pending
)
report("v3.160 pending octics", {w: real[w] for w in sorted(pending)}, (15, 845, 658))
report("v3.160 R", real, (961, 52742, 42745))
report("v3.160 Q", rational, (944, 52688, 42712))
assert all(ms <= real[w] for w, ms in rational.items())
distribution = [
    (2, 21, 21, 21, 21),
    (4, 225, 180, 225, 180),
    (6, 1406, 1068, 1406, 1068),
    (8, 5209, 3988, 5197, 3987),
    (10, 11663, 9165, 11659, 9161),
    (12, 15715, 12678, 15712, 12676),
    (14, 12314, 10192, 12306, 10186),
    (16, 5245, 4509, 5225, 4496),
    (18, 944, 944, 937, 937),
]
for table, offset in ((real, 1), (rational, 3)):
    m = Counter()
    o = Counter()
    for w, masks in table.items():
        a, b = counts(w, masks)
        m.update(a)
        o.update(b)
    assert sorted(m) == [r[0] for r in distribution]
    assert all((m[r[0]], o[r[0]]) == r[offset : offset + 2] for r in distribution)
    assert (sum(m[i] for i in (2, 4, 6)), sum(o[i] for i in (2, 4, 6))) == (1652, 1269)

low = minimum(real, "minimum160")
assert low == minimum(rational, "minimum160")
assert low == [r for r in final if r[0] not in (first, second, quintic)]
patterns = Counter(tuple(w.count(d) for d in "123") for w, *_ in low)
assert patterns == {(2, 8, 0): 13, (1, 7, 1): 8}
print("Minimum profiles by degree pattern", sorted(patterns.items()))
grouping = Counter()
for w, m, size, pairs in low:
    a, b = [s for s, digit in zip(labels, w) if int(digit) % 2]
    assert pairs == a + ":1," + b + ":1"
    assert m == "255" and size == "1" and len(bits(w)) == 8
    grouping[(len(a), len(b), len(set(a) & set(b)), w.count("3"))] += 1
print("Real split sizes, intersection, profiles without/with a cubic")
groups = [
    (1, 1, 0, 2, 0),
    (1, 2, 0, 4, 3),
    (1, 2, 1, 3, 0),
    (2, 2, 0, 1, 2),
    (2, 2, 1, 3, 3),
]
for i, j, c, a, b in groups:
    assert (grouping[i, j, c, 0], grouping[i, j, c, 1]) == (a, b)
    print(i, j, c, a, b)
assert sum(a + b for _, _, _, a, b in groups) == len(low) == 21
print(
    "All 21 minimum rows, 120 permutations, profile orbits and Burnside sums verified."
)


# v3.161. A center and an unordered partition of the other four labels.
def frames(w):
    for i in vertices:
        a = int(w[int(i) - 1])
        if a not in (1, 2):
            continue
        j, *tail = vertices.replace(i, "")
        for k in tail:
            l, m = (s for s in tail if s != k)
            groups = (
                [[i]]
                + [[t, key(i + t)] for t in (j, k, l, m)]
                + [
                    [key(j + k), key(l + m)],
                    [key(j + l), key(k + m)],
                    [key(j + m), key(k + l)],
                ]
            )
            assert sorted(sum(groups, [])) == sorted(labels)
            degrees = tuple(sum(int(w[labels.index(z)]) for z in g) for g in groups)
            if degrees in [(2,) * 6 + (3, 3), (1, 3, 3, 3, 3, 1, 2, 2)]:
                targets = [
                    sum(
                        1 << bits(w).index(labels.index(z))
                        for z in g
                        if labels.index(z) in bits(w)
                    )
                    for g in groups
                ]
                yield i + j + k + l + m, a, targets


def passes(m, a, targets):
    _, p, b, c, d, q, r, g = targets
    if a == 2:
        return not (m & q or (m & p and m & b) or (m & c and m & d))
    return not (m & r and m & g)


before_R = {(w, m) for w, values in real.items() for m in values}
before_Q = {(w, m) for w, values in rational.items() for m in values}
systems = {w: list(frames(w)) for w in sorted(flags)}
rows161 = []
for w, ff in systems.items():
    for perm, a, t in ff:
        masks = real.get(w, set())
        passed = {m for m in masks if passes(m, a, t)}
        rows161.append(" ".join(map(str, [w, perm, a, len(masks), len(passed)])))
assert len(rows161) == 116
assert rows161 == [" ".join(z) for z in rows("frames161")]
sets161 = []


def tot(table):
    n, b = Counter(), Counter()
    for w, ms in table.items():
        x, y = counts(w, ms)
        n.update(x)
        b.update(y)
    return len(table), n.total(), b.total()


for a, expected, changed, after in [
    (2, {1: 62, 2: 7, 3: 1}, 57, [(961, 50448, 41027), (944, 50394, 40994)]),
    (1, {1: 35, 2: 1}, 5, [(961, 50397, 40984), (944, 50343, 40951)]),
]:
    level = {w: [t for t in ff if t[1] == a] for w, ff in systems.items()}
    level = {w: ff for w, ff in level.items() if ff}
    sets161.append(set(level))
    assert Counter(map(len, level.values())) == expected
    print(
        "Center degree",
        a,
        "profiles, frames, affected profiles",
        len(level),
        sum(map(len, level.values())),
        changed,
    )
    for T, answer in zip((real, rational), after, strict=True):
        altered = []
        for w, ff in level.items():
            if w not in T:
                continue
            good = {m for m in T[w] if all(passes(m, a, g) for _, _, g in ff)}
            if good != T[w]:
                altered.append(w)
                assert good
                T[w] = good
        assert len(altered) == changed
        report("After condition, center degree " + str(a), T, answer)
print("Overlap", sorted(sets161[0] & sets161[1]))
assert len(sets161[0] & sets161[1]) == 5
quart = "200002222032102"
oc = "210001222011222"
assert order[quart] == 1 and encode(quart, "25") == 64
assert order[oc] == 2
for w in (quart, oc):
    assert real[w] == rational[w]
    print("Before classification", w, tot({w: real[w]}))
assert encode(oc, "34") == 16 and encode(oc, "35") == 32
assert orbit(oc, 16) == {16, 32} and orbit(oc, 0) == {0}
assert oc in pending and quart not in octics
pending.remove(oc)
print(
    "pending after",
    tot({w: real[w] for w in pending}),
    tot({w: {m for m in real[w] if rho(m) == 12} for w in pending}),
)
for w, keep in [(quart, {64}), (oc, {0, 16, 32})]:
    assert keep <= real[w]
    real[w] = keep
    del rational[w]
for T in [real, rational]:
    report("New", T, tot(T))
    assert minimum(T, "minimum161") == low[:18]
for w in ["200002222021212", "200002222221210"]:
    t = encode(w, "1 14 24 34")
    assert order[w] == 2
    assert t == (105 if w.endswith("212") else 201)
    print(w, t, tot({w: real[w]}))
    for T in [real, rational]:
        bad = {m for m in T[w] if (m & t) == t}
        assert sorted(bad) == [t, t + 2, t + 4] and tot({w: bad}) == (1, 3, 2)
        print("Extra removed", sorted(bad), counts(w, bad))
        T[w] = T[w] - bad
for T in [real, rational]:
    report("After extra", T, tot(T))
# Final ledger. Count masks and orbits separately by real multiplicity.
assert all(ms <= real[w] for w, ms in rational.items())
assert tot(real) == (961, 50299, 40904) and tot(rational) == (942, 50241, 40868)
assert tot({w: real[w] for w in pending}) == (14, 770, 610)
assert tot({w: {m for m in real[w] if rho(m) == 12} for w in pending}) == (14, 262, 205)
assert all(real[w] == rational[w] for w in pending)
summary161 = [
    (2, 18, 18, 18, 18),
    (4, 197, 160, 197, 160),
    (6, 1253, 955, 1253, 955),
    (8, 4720, 3633, 4708, 3632),
    (10, 10884, 8591, 10880, 8587),
    (12, 15055, 12179, 15052, 12177),
    (14, 12033, 9961, 12025, 9955),
    (16, 5196, 4464, 5173, 4449),
    (18, 943, 943, 935, 935),
]
for idx, T in enumerate((real, rational)):
    out = [Counter(), Counter()]
    for w, ms in T.items():
        for line, q0 in zip(out, counts(w, ms), strict=True):
            line.update(q0)
    assert sorted(out[0]) == list(range(2, 19, 2))
    for row in summary161:
        assert tuple(line[row[0]] for line in out) == row[1 + idx * 2 : 3 + idx * 2]
    assert [sum(line[n] for n in [2, 4, 6]) for line in out] == [1468, 1133]
    assert minimum(T, "minimum161") == low[:18]
assert all(
    real[w] == rational[w] and len(real[w]) == 69 for w in [low[-1][0], low[-3][0]]
)
assert all(max(w[:5]) <= "1" for w, *_ in low[:18])
bycase = Counter()
for w, m, size, pm in low[:18]:
    i, j = [z.split(":")[0] for z in pm.split(",")]
    bycase[len(i), len(j), len(set(i) & set(j)), w.count("3")] += 1
for i, j, c, n, y in [
    (1, 1, 0, 2, 0),
    (1, 2, 0, 4, 3),
    (1, 2, 1, 3, 0),
    (2, 2, 0, 1, 2),
    (2, 2, 1, 1, 2),
]:
    assert (bycase[i, j, c, 0], bycase[i, j, c, 1]) == (n, y)
    print(i, j, c, n, y)
print("v3.161 verified: 18 profiles, 11 without and 7 with a cubic, all masks 255.")


# Compare the five rejection sets before any v3.161 test has been applied.
# An entry is a (profile, mask) pair. The orbit key retains the profile.
def check_orders(field, before, final, expected):
    reject = [set() for _ in range(5)]
    for word, mask in before:
        for _, degree, targets in systems[word]:
            if not passes(mask, degree, targets):
                reject[2 - degree].add((word, mask))
        if word == quart and (field == "Q" or mask != 64):
            reject[2].add((word, mask))
        if word == oc and (field == "Q" or mask not in {0, 16, 32}):
            reject[3].add((word, mask))
        if word in {"200002222021212", "200002222221210"}:
            required = encode(word, "1 14 24 34")
            if mask & required == required:
                reject[4].add((word, mask))

    def orbit_keys(entries):
        return {(w, rep[w][m]) for w, m in entries}

    for entries in reject:
        # Each test removes entire orbits before it is combined with any other.
        assert entries == {(w, n) for w, m in orbit_keys(entries) for n in orbit(w, m)}
    pairwise = {}
    for i, j in combinations(range(5), 2):
        both = reject[i] & reject[j]
        if both:
            pairwise[i, j] = len(both), len(orbit_keys(both))
    assert pairwise == {(0, 2): (105, 105), (0, 3): (27, 17), (0, 4): (17, 12)}
    multiple = {z for z, n in Counter(z for s in reject for z in s).items() if n > 1}
    assert (len(multiple), len(orbit_keys(multiple))) == (149, 134)
    removed = before - {(w, m) for w, values in final.items() for m in values}
    assert len(before) - len(removed) == sum(map(len, final.values()))
    same, trials = 0, 0
    for perm in permutations(range(5)):
        used = set()
        steps = [None] * 5
        for i in perm:
            new = reject[i] - used
            steps[i] = len(new), len(orbit_keys(new))
            used.update(new)
        assert used == removed
        matches = steps == expected
        assert matches == all(perm.index(0) < perm.index(i) for i in (2, 3, 4))
        same += matches
        trials += 1
    assert (same, trials) == (30, 120)
    print(field, "overlap (masks, orbits)", len(multiple), len(orbit_keys(multiple)))
    print(field, "same final set", trials, "same counts per test", same)


base_rows = [(2294, 1718), (51, 43)]
check_orders("R", before_R, real, base_rows + [(55, 55), (37, 21), (6, 4)])
check_orders("Q", before_Q, rational, base_rows + [(56, 56), (40, 23), (6, 4)])
singleton_counts = Counter(w[:5].count("1") for w, *_ in low[:18])
assert singleton_counts == {0: 6, 1: 10, 2: 2}
print(
    "At rho=2, profiles by number of supported singleton splits",
    sorted(singleton_counts.items()),
)


# v3.162. In the first and third rows all listed bits must be clear.
# The middle row requires at least one of the three bits to be clear.
tests162 = [
    ("000002232210222", "13 34", 34, 1, (204, 204), (140, 140), (64, 64)),
    ("000002322212022", "12 15 25", 41, 1, (222, 222), (28, 28), (194, 194)),
    ("000003222222120", "12 13 23", 19, 2, (224, 126), (192, 106), (32, 20)),
]
assert [r[0] for r in low[3:6]] == [r[0] for r in tests162]
print("v3.162 profile, test, stabilizer, before, removed and remaining (masks, orbits)")
for i, (w, labels162, test, stabilizer, old, removed, retained) in enumerate(tests162):
    assert order[w] == stabilizer and w not in pending
    assert encode(w, labels162) == test and orbit(w, test) == {test}
    assert real[w] == rational[w] and tot({w: real[w]})[1:] == old
    for table in (real, rational):
        if i == 1:
            bad = {m for m in table[w] if (m & test) == test}
        else:
            bad = {m for m in table[w] if m & test}
        assert tot({w: bad})[1:] == removed
        table[w] = table[w] - bad
        assert tot({w: table[w]})[1:] == retained
    assert real[w] == rational[w]
    least = min(map(rho, real[w]))
    lowest = sorted(m for m in real[w] if rho(m) == least)
    assert (least, lowest) == [(6, [221]), (4, [223, 247]), (8, [236])][i]
    print(w, test, stabilizer, old, removed, retained, "minimum", least, lowest)

new_octic = "211001122001223"
assert new_octic in pending and order[new_octic] == 1 and len(pending) == 14
assert encode(new_octic, "34") == 8 and 8 in real[new_octic]
assert real[new_octic] == rational[new_octic]
assert tot({new_octic: real[new_octic]}) == (1, 28, 28)
real[new_octic] = {8}
del rational[new_octic]
pending.remove(new_octic)
assert all(real[w] == rational[w] for w in pending)
assert tot({w: real[w] for w in pending}) == (13, 742, 582)
assert tot({w: {m for m in real[w] if rho(m) == 12} for w in pending}) == (13, 254, 197)
print("Octic", new_octic, "R retains 8, Q none. Pending 13: 742/582, at 12: 254/197.")
assert all(ms <= real[w] for w, ms in rational.items())
summary162 = [
    (2, 15, 15, 15, 15),
    (4, 182, 147, 182, 147),
    (6, 1208, 919, 1208, 919),
    (8, 4636, 3569, 4624, 3568),
    (10, 10779, 8512, 10775, 8508),
    (12, 14970, 12114, 14967, 12112),
    (14, 11993, 9929, 11985, 9923),
    (16, 5187, 4456, 5163, 4440),
    (18, 942, 942, 934, 934),
]
for field, table, offset, expected, reductions in [
    ("R", real, 1, (961, 49912, 40603), (387, 301)),
    ("Q", rational, 3, (941, 49853, 40566), (388, 302)),
]:
    report("v3.162 " + field, table, expected)
    out = [Counter(), Counter()]
    for w, ms in table.items():
        for line, counter in zip(out, counts(w, ms), strict=True):
            line.update(counter)
    assert sorted(out[0]) == list(range(2, 19, 2))
    for row in summary162:
        assert tuple(line[row[0]] for line in out) == row[offset : offset + 2]
    assert (
        tuple(
            sum(row[j] for row in summary161) - expected[j - offset + 1]
            for j in (offset, offset + 1)
        )
        == reductions
    )
    small = {w: {m for m in ms if rho(m) <= 6} for w, ms in table.items()}
    assert tot({w: ms for w, ms in small.items() if ms}) == (334, 1405, 1081)
    remaining = minimum(table, "minimum162")
    assert remaining == low[:3] + low[6:18]
    print(
        field,
        "removed",
        reductions,
        "at 2,4,6 together 334 profiles, 1405 masks, 1081 orbits",
    )
assert Counter(w[:5].count("1") for w, *_ in remaining) == {0: 3, 1: 10, 2: 2}
assert Counter(w.count("3") for w, *_ in remaining) == {0: 11, 1: 4}
print(
    "15 minimum candidates, all mask 255. Singleton counts 3,10,2. Cubic counts 11,4."
)

# Two disjoint complete classifications in v3.163.
w1, w2 = "000002223221220", "110002011322221"
for w, st, old, ms in [
    (w1, 1, (1, 228, 228), {0, 8}),
    (w2, 2, (1, 46, 28), {0, 1, 18, 34}),
]:
    assert real[w] == rational[w] and ms <= real[w]
    assert order[w] == st and tot({w: real[w]}) == old
    assert all(orbit(w, i) <= ms for i in ms)
    print(w, "before", old, "after", tot({w: ms}), "over Q none")
    real[w] = ms
    del rational[w]
assert encode(w1, "15") == 8 and w1 not in pending
assert orbit(w2, 18) == {18, 34} and orbit(w2, 1) == {1}
pending.remove(w2)
assert tot({w: real[w] for w in pending}) == (12, 696, 554)
assert tot({w: {m for m in real[w] if rho(m) == 12} for w in pending}) == (12, 237, 187)
print("12 remaining octics: 696/554, at 12: 237/187.")
assert all(ms <= real[w] for w, ms in rational.items())
summary163 = [
    (2, 14, 14, 14, 14),
    (4, 177, 142, 177, 142),
    (6, 1189, 900, 1189, 900),
    (8, 4590, 3523, 4578, 3522),
    (10, 10707, 8443, 10703, 8439),
    (12, 14898, 12049, 14895, 12047),
    (14, 11952, 9893, 11942, 9886),
    (16, 5175, 4446, 5149, 4428),
    (18, 942, 942, 932, 932),
]
for field, table, offset, total in [
    ("R", real, 1, (961, 49644, 40352)),
    ("Q", rational, 3, (939, 49579, 40310)),
]:
    report("v3.163 " + field, table, total)
    n, b = Counter(), Counter()
    for w, ms in table.items():
        x, y = counts(w, ms)
        n.update(x)
        b.update(y)
    assert sorted(n) == list(range(2, 19, 2))
    for row in summary163:
        assert (n[row[0]], b[row[0]]) == row[offset : offset + 2]
    small = {w: {m for m in ms if rho(m) <= 6} for w, ms in table.items()}
    assert tot({w: ms for w, ms in small.items() if ms}) == (333, 1380, 1056)
    records = minimum(table, "minimum163")
    assert records == [a for a in remaining if a[0] != w1]
    assert Counter(w[:5].count("1") for w, *_ in records) == {0: 2, 1: 10, 2: 2}
    assert Counter(w.count("3") for w, *_ in records) == {0: 11, 1: 3}
    print(field, "at 2,4,6: 333 profiles, 1380 masks, 1056 orbits.")
print("14 minimum profiles, mask 255. Singleton counts 2,10,2. Cubic counts 11,3.")
assert {row[0] for row in rows("allocations152")} - {w for w, ms in real.items() if ms} == {
    "100000311321321", "110002011333111", "111102000223122"
}
for desc, table in (("R", real), ("Q", rational)):
    for k0 in (7, 8, 9):
        sub = {w: ms for w, ms in table.items() if sum(i >= '2' for i in w) == k0}
        print(desc, "number of heavy splits", k0, "profiles, masks, orbits", tot(sub))
for table,expected in ((real,(196,20890,15066)),(rational,(188,20852,15050))):
    actual = tot({w: ms for w,ms in table.items() if sum(i >= '2' for i in w) >= 7})
    assert actual == expected
    print("At least seven heavy splits:", actual)

# Match the actual profile set and every choice of six to the inherited table.
six = set()
for word, masks in real.items():
    heavy_labels = [labels[i] for i in bits(word)]
    if masks and len(heavy_labels) >= 7:
        for obs in combinations(heavy_labels, 6):
            six.add((word, frozenset(obs)))
with (data.parent / 'results' / 'choices167.tsv').open(encoding='ascii',newline='') as f:
    rows167 = list(DictReader(f, delimiter='\t'))
assert len(six) == len(rows167) == 2016
assert six == {(r['profile'], frozenset(r['observed'].split(','))) for r in rows167}
assert len({word for word, obs in six}) == 196
low = {w for w, masks in real.items() if any(rho(m)==2 for m in masks)}
minimum_choices = [r for r in rows167 if r['profile'] in low]
assert len(low)==14 and len(minimum_choices)==392
assert all(r['new_bound']=='1' for r in minimum_choices)
print("All 2016 choices match the 196 real profiles in the restricted table, including 392 minimum choices.")
