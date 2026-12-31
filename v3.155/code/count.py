import limit
from itertools import permutations, combinations
from pathlib import Path
from collections import Counter

base = Path(__file__).resolve().parents[1] / "data"
w = "211001021032203"


def rows(name):
    return [r.split() for r in (base / (name + ".txt")).read_text().splitlines()]


p = rows("pencils152")
assert len(p) == 32 and [r for r in p if r[2] == "7"] == [
    [w, "25", "7", "4333111", "2"]
]
assert Counter(r[2] for r in p) == {"6": 6, "7": 1, "8": 25}
labels = list("12345") + ["".join(x) for x in combinations("12345", 2)]
stab = []
for perm in permutations("12345"):
    if all(
        w[labels.index("".join(sorted(perm[int(x) - 1] for x in s)))] == n
        for s, n in zip(labels, w)
    ):
        stab.append("".join(perm))
assert stab == ["12345"]
bits = [s for s, n in zip(labels, w) if int(n) >= 2]
assert bits == ["1", "14", "24", "25", "34", "45"]
mask = sum(1 << bits.index(s) for s in ["1", "14", "24", "45"])
a = rows("allocations152")
assert len(a) == 62232
table = {r[0]: set() for r in a}
prior = {
    "000002222222220": set(range(511)),
    "210001211333010": {16},
    "211001111003133": {6},
    "100000322310321": {32},
    "110002311210330": {0, 8, 16},
    "111001103113023": {3, 4, 8},
    "111101102103033": {6},
}
for z, m, _, yes in a:
    if yes == "1" and (z not in prior or int(m) in prior[z]):
        table[z].add(int(m))
old = table[w]
assert mask == 39 and mask in old and len(old) == 41
print("stabilizer", stab, "bits", bits, "mask", mask)
print("old distribution", sorted(Counter(18 - 2 * i.bit_count() for i in old).items()))
assert len(rows("minimum153")) == 29 and all(r[0] != w for r in rows("minimum153"))


def count(table):
    total = orbits = 0
    hist = Counter()
    for z, masks in table.items():
        assert masks
        big = [s for s, n in zip(labels, z) if int(n) > 1]
        group = []
        for perm in perms:
            if all(z[i] == z[j] for i, j in enumerate(perm)):
                group.append([big.index(labels[perm[labels.index(s)]]) for s in big])
        seen = set()
        for m in sorted(masks):
            total += 1
            if m in seen:
                continue
            orbit = {sum(((m >> i) & 1) << j for i, j in enumerate(g)) for g in group}
            assert orbit <= masks
            seen.update(orbit)
            orbits += 1
            hist[18 - 2 * m.bit_count()] += 1
    print(len(table), total, orbits, sorted(hist.items()))
    return len(table), total, orbits


perms = [
    [labels.index("".join(sorted(p[int(i) - 1] for i in s))) for s in labels]
    for p in permutations("12345")
]
assert count(table) == (964, 54514 - 16, 43774)
table[w] = {mask}
assert count(table) == (964, 54458, 43734)
for z in [
    "211001111003133",
    "110002311210330",
    "111001103113023",
    "111101102103033",
    w,
]:
    del table[z]
assert count(table) == (959, 54449, 43725)
