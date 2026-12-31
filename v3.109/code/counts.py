"""Check v3.105 (5) from the inherited lists and count (20) by disjoint subsets.

This checker uses the 48 orders and 212 sign assignments as inputs. It does not
derive the sign test or certify the exclusions in the route table.
"""
import limit
from collections import Counter
from csv import DictReader
from itertools import combinations
from pathlib import Path

if not __debug__:
    raise RuntimeError("Run without -O or -OO.")

ROOT = Path(__file__).resolve().parents[1]
QUADS = "FHIJLNO"
ORDER = "AB" + QUADS


def table(name):
    with (ROOT / name).open(encoding="ascii", newline="") as f:
        return list(DictReader(f, delimiter="\t"))


def labels(w):
    assert all(w.count(x) in (0, 2) for x in QUADS)
    return "".join(x for x in QUADS if w.count(x) == 2)


def inputs():
    orders = []
    for line in (ROOT / "data/survivors.txt").read_text("ascii").splitlines():
        left, right = line.split()[1].upper().split("M")
        w = right + left
        if w.index("G") > w.index("K"):
            w = w[::-1]
        orders.append(w)
    assignments = table("results/f_assignments.tsv")
    assert len(orders) == 48 and len(assignments) == 212
    assert len({tuple(a.values()) for a in assignments}) == 212
    for a in assignments:
        row, gap = int(a["row"]), int(a["gap"])
        assert 1 <= row <= len(orders)
        w = orders[row - 1]
        assert 0 <= gap <= len(w)
        assert w[:gap] + "q" + w[gap:] == a["order"]
    general = Counter(map(labels, orders))
    double = Counter(labels(a["order"]) for a in assignments)
    assert general == {"": 2, "I": 6, "L": 6, "N": 4, "O": 4,
                       "IL": 8, "IO": 8, "LN": 8, "NO": 2}
    assert double == {"": 36, "I": 52, "L": 52, "N": 24, "O": 24, "IO": 12, "LN": 12}
    print("v3.105 (5): 48 orders and 212 assignments give 9 and 7 sets of marked quadratics.")
    return general, double


def generate():
    words = {}
    for eps, marked in enumerate(inputs()):
        sets = {s for t in marked for j in range(len(t) + 1) for s in combinations(t, j)}
        assert [sum(len(s) == j for s in sets) for j in range(3)] == [1, 4, 4 - 2 * eps]
        for partial in sorted(sets):
            one = set(partial) | ({"F"} if eps else set())
            available = [x for x in QUADS if x not in one]
            for r in range(len(available) + 1):
                k = 12 - len(one) - 2*r
                if not 0 <= k <= 2:
                    continue
                for full in combinations(available, r):
                    for single in combinations("AB", k):
                        count = {x: 2 if x in full else int(x in one or x in single)
                                 for x in ORDER}
                        w = "".join(str(count[x]) for x in ORDER)
                        partner = "".join(str(count[x]) for x in "BAFJLHION")
                        assert w not in words and sum(count.values()) == 12
                        words[w] = eps, "".join(full), partner
    for w, (eps, full, partner) in words.items():
        e, f, other = words[partner]
        assert w == other and eps == e and len(full) == len(f)
    return words


def check_table(words, selected, filename):
    rows = table("results/" + filename)
    expected = {(w, words[w][0], words[w][1], min(w, words[w][2])) for w in selected}
    actual = {(a["motion_" + ORDER], int(a["epsilon"]), a["full"], a["representative"])
              for a in rows}
    assert len(rows) == len(selected) and actual == expected


def main():
    words = generate()
    check_table(words, set(words), "initial12.tsv")
    reps = {w for w in words if w <= words[w][2]}
    fixed = {w for w in reps if w == words[w][2]}
    routes = table("data/routes12.tsv")
    chosen = {a["word"] for a in routes}
    assert len(chosen) == len(routes) == 42 and chosen <= reps
    assert {a["word"] for a in routes if a["allmarks"] == "1"} == {"010222212", "001212222"}
    excluded = chosen | {words[w][2] for w in chosen}
    left = set(words) - excluded
    check_table(words, left, "remaining59.tsv")
    assert fixed & excluded == {"002212122", "002222211", "112020222"}
    assert fixed & left == {"000222222", "110212122", "110222211", "112202022", "112222200"}
    tally = {}
    for key in sorted({(e, len(f)) for e, f, _ in words.values()}):
        group = {w for w, (e, f, _) in words.items() if (e, len(f)) == key}
        tally[key] = len(group), len(group & excluded), len(group & left), len(group & left & reps)
    assert tally == {(0, 4): (20, 10, 10, 6), (0, 5): (73, 53, 20, 11), (0, 6): (7, 6, 1, 1),
                     (1, 4): (24, 6, 18, 9), (1, 5): (16, 6, 10, 5)}
    assert (len(words), len(reps), len(fixed)) == (140, 74, 8)
    assert (len(left), len(left & reps), len(left & fixed)) == (59, 32, 5)
    print("Table (20): 140 words, 74 classes and 8 fixed. Left: 59 words, 32 classes and 5 fixed.")


if __name__ == "__main__":
    main()
