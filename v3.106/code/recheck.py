"""Independent subset enumeration and signed-minor check of motion.tsv.

All input data are read relative to the distribution root. The witness
column is not used. Every classification is recalculated before comparison.
"""
import limit
import csv
from collections import Counter
from functools import cache
from itertools import combinations, permutations
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
ORDER = "ABFHIJLNO"
Q = ORDER[2:]
LABELS = "ABFGHIJKLMNO"
# Entries of the indicator vector away from label 5, encoded as bits 0 to 3.
E = dict(zip(LABELS, (1, 2, 3, 5, 9, 14, 6, 10, 13, 12, 11, 7), strict=True))


def table(name):
    with (ROOT / name).open(encoding="utf-8", newline="") as f:
        return list(csv.reader(f, delimiter="\t"))


@cache
def independent(word):
    """Some square minor of the indicated columns is nonzero over Z."""
    size = len(word)
    for rows in combinations(range(4), size):
        det = 0
        for p in permutations(rows):
            if all((E[x] >> i) & 1 for x, i in zip(word, p, strict=True)):
                det += (-1) ** sum(i > j for i, j in combinations(p, 2))
        if det:
            return True
    return False


@cache
def span(word):
    assert independent(word)
    return frozenset(x for x in LABELS if not independent(word + x))


def inputs():
    lines = (ROOT / "data/survivors.txt").read_text("ascii").splitlines()
    assert len(set(lines)) == len(lines) == 48
    strings = []
    for line in lines:
        word = line.split()[1].upper()
        assert all(word.count(x) == 1 for x in "ABGKM")
        assert all(word.count(x) in (0, 2) for x in Q)
        i = word.index("M")
        word = word[i+1:] + word[:i]
        strings.append(word if word.index("G") < word.index("K") else word[::-1])
    # No singleton lies between the marks. Every marked quadratic has
    # either both simple roots in the interval or neither, giving the
    # excluded interval for a moving root whose partner is stationary.
    for word in strings:
        inner = word[word.index("G")+1:word.index("K")]
        assert not set(inner).intersection("AB")
        assert all(inner.count(x) in (0, 2) for x in Q)
    all_marks = {frozenset(w) & set(Q) for w in strings}
    assert all_marks == set(map(frozenset, ("", "I", "L", "N", "O", "IL", "IO", "LN", "NO")))

    head, *rows = table("results/f_assignments.tsv")
    assert head[:3] == ["row", "gap", "order"]
    assert len(set(map(tuple, rows))) == len(rows) == 212
    double_marks = Counter()
    for row, gap, order, *_ in rows:
        assert 1 <= int(row) <= 48
        base, pos = strings[int(row)-1], int(gap)
        assert 0 <= pos <= len(base)
        assert order == base[:pos] + "q" + base[pos:]
        marked = frozenset(order) & set(Q)
        double_marks["".join(sorted(marked))] += 1
        # A partial I or O leaves the HJLN plane group unmarked.
        # A partial L or N leaves the HIJO plane group unmarked.
        for partial, group in (("IO", "HJLN"), ("LN", "HIJO")):
            if marked.intersection(partial):
                assert marked.isdisjoint(group)
    assert double_marks == {"": 36, "I": 52, "L": 52, "N": 24,
                            "O": 24, "IO": 12, "LN": 12}
    assert all(not independent(w) and all(independent("".join(z))
               for z in combinations(w, 3)) for w in ("HIJO", "HJLN"))
    print("Checked 48 orders and 212 double-root records. Both unmarked-group tests pass.")
    return all_marks, set(map(frozenset, double_marks))


def vectors(eps, marks):
    # Choose the two-root labels first, then the single moving roots.
    pool = Q.replace("F", "") if eps else Q
    for size in range(3, 6):
        need = 10 - 2*size - eps
        if need < 0:
            continue
        for full in combinations(pool, size):
            remaining = [x for x in "AB"+pool if x not in full]
            for singles in combinations(remaining, need):
                part = set(singles).intersection(Q)
                if any(part <= pattern for pattern in marks):
                    m = {x: 2*int(x in full) + int(x in singles) +
                         eps*int(x == "F") for x in LABELS}
                    assert sum(m.values()) == 10
                    yield m, full, singles, part


def classify(eps, m, full, singles, part, double_marks):
    if eps and not any(part <= mark for mark in double_marks):
        return "sign"
    centers = []
    for a, b in combinations(full, 2):
        pair = a+b
        other = span(pair).difference(pair)
        if not other:
            continue
        assert (pair, "".join(other)) in (("HN", "B"), ("JO", "A"))
        if any(m[y] for y in other):
            return "moving"
        centers.append(pair)
    if not centers:
        return "free"

    stationary = {x: 1 + int(x in Q) - m[x] - eps*int(x == "F") for x in LABELS}
    assert sum(stationary.values()) == 9-eps
    profiles = []
    for pair in centers:
        degrees = {}
        for x in ORDER:
            if not m[x] or x in pair or (eps and x == "F"):
                continue
            plane = span(pair+x)
            d = 5 - sum(stationary[y] for y in plane)
            if eps:
                d -= 2*int("F" in plane)
                if (x in singles or len(full) >= 4) and d < 2*m[x]:
                    return "q"
            degrees[x] = d
        profiles.append(degrees)
    if eps:
        assert "".join(full) in ("HIJO", "HJLN") and len(singles) == 1
        assert all(sorted(ds.values()) == [2, 4, 4] for ds in profiles)
        return "special"

    assert len(full) >= 4
    for ds in profiles:
        # The orbit of an unordered pair is a regular graph. On d vertices
        # of positive valency r<d it has size dr/2, an integer.
        possible = None
        for x, d in ds.items():
            if x in full:
                assert 2 <= d <= 4
                orbits = {d*r//2 for r in range(1, d) if d*r % 2 == 0}
                possible = orbits if possible is None else possible & orbits
        assert possible is not None
        ds["n"] = {n for n in possible if all(ds[x] > 0 and
                   n % (2*ds[x]) == 0 for x in singles)}
    if any(not ds["n"] for ds in profiles):
        return "pencil"
    assert len(full) == 4 and len(singles) == 2
    for ds in profiles:
        x, y = singles
        if not any(n <= ds[x]*ds[y] for n in ds["n"]):
            return "simple"
    assert all(ds["n"] == {4} and all(ds[x] == 2 for x in singles)
               and all(ds[y] == 4 for y in full if y in ds) for ds in profiles)
    return "V4"


def main():
    general, double = inputs()
    expected = {}
    for eps in (0, 1):
        counts = Counter()
        for m, full, singles, part in vectors(eps, general):
            v = "".join(str(m[x]) for x in ORDER)
            reason = classify(eps, m, full, singles, part, double)
            key = str(eps), v
            assert key not in expected
            expected[key] = reason
            counts[reason] += 1
        target = ({"moving": 67, "free": 109, "pencil": 54, "simple": 4, "V4": 2},
                  {"sign": 16, "moving": 34, "free": 42, "q": 26, "special": 4})[eps]
        assert counts == target, counts
        print("epsilon", eps, "total", sum(counts.values()),
              " ".join(f"{k}={counts[k]}" for k in target))
    assert {v for (_, v), r in expected.items() if r == "V4"} == {"000212221", "000222112"}
    assert {v for (_, v), r in expected.items() if r == "special"} == {
        "001202221", "001212220", "001222012", "001222102"}
    header, *rows = table("results/motion.tsv")
    assert header == ["epsilon", "motion_" + ORDER, "reason", "witness"]
    assert len(expected) == len(rows) == 358
    for eps, vector, reason, _ in rows:
        assert expected.pop((eps, vector)) == reason, (eps, vector, reason)
    assert not expected
    print("All 358 motion vectors and classifications agree. Witness column unused.")


if __name__ == "__main__":
    main()
