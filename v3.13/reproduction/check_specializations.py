"""Optional author-side cross-check. Run with python -B, from the archive root.

Read the records and CSV directly. Count minimum hitting sets by disjoint
include/exclude branches. Check the existing proof under 204 substitutions.
The proof's numbering and equality semantics are shared with the main check.
No project module, SAT solver, cell gate clause or selector clause is needed.
"""
import csv
from functools import cache
from itertools import combinations
import json
from pathlib import Path
import resource

resource.setrlimit(resource.RLIMIT_AS, (27_500_000_000, 27_500_000_000))
if not __debug__:
    raise RuntimeError("Enable assertions")
ROOT = Path(__file__).resolve().parents[1]


def read(path):
    return json.loads((ROOT / path).read_text(encoding="utf-8"))


def cells_from_coordinates():
    points = [(a, b) for a in range(9) for b in range(9) if a <= b]
    cells = set()
    for d in range(5):
        for c in range(d, 9):
            cells.add(tuple(i for i, (x, y) in enumerate(points) if d <= x and y <= c))
            for b in range(c, 9):
                cells.add(tuple(i for i, (x, y) in enumerate(points) if y == b and d <= x <= c))
    cells = sorted((a for a in cells if len(a) > 1), key=lambda a: (len(a), a))
    assert len(cells) == 140 and cells[139] == tuple(range(45))
    return cells


def mask(indices):
    return sum(1 << j for j in set(indices))


def records(cells):
    mandatory = read("upstream/mandatory.json")["ids"]
    assert len(set(mandatory)) == len(mandatory) == 21 and mandatory[-1] == 139
    data = read("upstream/classification.json")["cells"]
    labels = [data[i]["labels"] for i in mandatory[:-1]]
    labels.append(read("upstream/one_cell.json")["seven"]["labels"])
    for path in ["upstream/pair_repairs.json", "upstream/mincore_witnesses.json",
                 "evidence/new_tables.json"]:
        labels.extend(item["labels"] for item in read(path))
    assert len(labels) == 72
    violations = []
    for j, row in enumerate(labels):
        assert len(set(row)) == len(row) == 45
        assert all(type(x) is int and 0 <= x < (128 if j == 20 else 64) for x in row)
        bad = []
        for i, group in enumerate(cells):
            prefix = (1 << (len(group) - 1).bit_length()) - 1
            if any((row[a] ^ row[b]) & prefix == 0 for a, b in combinations(group, 2)):
                bad.append(i)
        violations.append(mask(bad))
    assert violations[:21] == [1 << i for i in mandatory]
    assert all(e and not (e & mask(mandatory)) for e in violations[21:])
    return frozenset(mandatory), violations[21:]


def compact(edges):
    # A hit of a subset is already a hit of a superset.
    kept = []
    for e in sorted(set(edges), key=lambda x: (x.bit_count(), x)):
        if not any(s & e == s for s in kept):
            kept.append(e)
    return tuple(kept)


def branches(edges):
    options = [1 << i for i in range(140) if (edges[0] >> i) & 1]
    bit = max(options, key=lambda x: sum(bool(e & x) for e in edges))
    return bit, tuple(e for e in edges if not e & bit), compact(e & ~bit for e in edges)


@cache
def optimum(edges):
    if not edges:
        return 0, 1
    if edges[0] == 0:
        return 141, 0  # infeasible, larger than the whole ground set
    _, yes, no = branches(edges)
    a, n = optimum(yes)
    b, m = optimum(no)
    best = min(a + 1, b)
    return best, (n if a + 1 == best else 0) + (m if b == best else 0)


def minima(edges):
    if not edges:
        yield 0
        return
    if not edges[0]:
        return
    cost, _ = optimum(edges)
    bit, yes, no = branches(edges)
    if optimum(yes)[0] + 1 == cost:
        for tail in minima(yes):
            yield bit | tail
    if optimum(no)[0] == cost:
        yield from minima(no)


def check_catalogue(fixed, edges):
    root = compact(edges[:42])
    assert optimum(root) == (17, 5824)
    live = set(minima(root))
    counts = [len(live)]
    for edge in edges[42:]:
        live = {x for x in live if x & edge}
        counts.append(len(live))
    assert counts == [5824, 1372, 686, 560, 448, 406, 364, 316, 252, 204]
    root = compact(edges)
    assert optimum(root) == (17, 204) and set(minima(root)) == live
    optimum.cache_clear()
    families = []
    with (ROOT / "evidence/catalogue.csv").open(encoding="utf-8", newline="") as f:
        for j, row in enumerate(csv.DictReader(f)):
            large = frozenset(map(int, row["arbitrary_length_ids"].split()))
            small = frozenset(map(int, row["six_bit_ids"].split()))
            assert int(row["id"]) == j and len(large) == 38 and fixed <= large
            assert small == large - {139}
            families.append(large)
    assert len(families) == 204 and {mask(f - fixed) for f in families} == live
    print("PASS include/exclude, optimum 17 for both edge lists, survivors", counts)
    return families


def specialize(cells, families):
    # One bit position per catalogue row. For a valid label assignment in
    # that row all identifications forbidden by its own cells are false.
    full = (1 << len(families)) - 1
    present = [mask(i for i, f in enumerate(families) if c in f) for c in range(len(cells))]
    active = [i for i, x in enumerate(present) if x]
    variable = [c for c in active if present[c] != full]
    assert len(active) == 49 and len(variable) == 19
    pairs = list(combinations(range(45), 2))
    containing = {p: [i for i in active if set(p) <= set(cells[i])] for p in pairs}
    # Signed indices +v and -v are disjoint in this list. A set bit means
    # that the corresponding literal is known to be true in that row.
    fixed = [0] * (2 * 3973 + 1)
    db = [None]  # one-based clause addresses
    parent = dict.fromkeys(pairs, 0)
    number = 0
    splits = []
    for depth in range(1, 7):
        current = {}
        for p in pairs:
            early = [i for i in containing[p] if len(cells[i]) <= (1 << depth)]
            if any(present[i] == full for i in early):
                continue  # this equality is already the constant false
            number += 1
            current[p] = number
            for i in early:
                fixed[-number] |= present[i]
            if depth > 1:
                db.append((-number, parent[p]))
        count = 0
        for triple in combinations(range(45), 3):
            pp = tuple(combinations(triple, 2))
            if not all(p in parent for p in pp):
                continue
            prev = tuple(-parent[p] for p in pp[:2] if parent[p])
            child = [current.get(p, 0) for p in pp]
            db.append(prev + tuple(x for x in child if x))
            count += 1
            # Two equalities imply the third, possibly the constant false.
            for j, z in enumerate(child):
                x, y = child[(j+1) % 3], child[(j+2) % 3]
                if x and y:
                    db.append((-x, -y, z) if z else (-x, -y))
        parent = current
        splits.append(count)
    assert number == 3750 and len(db) - 1 == 195651 and splits[-1] == 617
    for column in [present[i] for i in variable] + [1 << j for j in range(len(families))]:
        number += 1
        fixed[number], fixed[-number] = column, full ^ column
    assert number == 3973
    # Deliberately omit all 107 cell guards, the disjunction and the
    # 1,632 choice guards. Preserve only their clause-number positions.
    db.extend([None] * (197391 + 1 - len(db)))
    print("PASS 204 substitutions, 195651 structural clauses, split counts", splits)
    return db, fixed, full


def replay(db, fixed, full, proof):
    assert proof and proof[-1]["clause"] == []
    skipped = 0
    for row in proof:
        lemma, hints = row["clause"], row["hints"]
        assert all(type(x) is int and 1 <= abs(x) <= 3973 for x in lemma)
        assert all(type(i) is int and 1 <= i < len(db) for i in hints)
        known = fixed.copy()
        live = full
        for x in lemma:
            live &= ~known[x]  # the lemma is already true on these removed rows
            known[-x] |= live
        for i in hints:
            if not live:
                break
            if db[i] is None:
                skipped += 1
                continue
            candidate = 0
            survivors = 0
            for lit in db[i]:
                possible = live & ~known[-lit]
                if possible:
                    # Reject unless all non-conflicting rows have just
                    # one possible literal, the same one in each row.
                    assert not candidate
                    candidate, survivors = lit, possible
            live = survivors  # all other rows reached a conflict
            if live:
                known[candidate] |= live
        assert not live, "An individual specialization failed"
        db.append(tuple(lemma))
    return skipped


def main():
    cells = cells_from_coordinates()
    families = check_catalogue(*records(cells))
    db, fixed, full = specialize(cells, families)
    proof = read("proofs/union_lrup.json")
    assert len(proof) == 35500
    try:
        replay(db.copy(), fixed, full, [{"clause": [], "hints": [195652]}])
    except AssertionError:
        pass
    else:
        raise AssertionError("Accepted an unsupported empty clause")
    skipped = replay(db, fixed, full, proof)
    print("PASS", len(proof), "lemmas at", len(families), "fixed choices, final empty clause")
    print("PASS unsupported empty clause rejected, omitted hint visits", skipped)


if __name__ == "__main__":
    main()
