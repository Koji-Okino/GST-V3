"""Additional check. Replay all clauses at 615 fixed choices in parallel.
Uses the same proof, equality interpretation and addresses as verify_proof.py.
The common target list is imported from model.py. No SAT solver is used.
"""
from pathlib import Path
import sys, json
from itertools import combinations
sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from model import read, targets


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


def specialize(cells, families):
    # One bit position per test row. For a valid label assignment in
    # that row all identifications forbidden by its own cells are false.
    full = (1 << len(families)) - 1
    present = [mask(i for i, f in enumerate(families) if c in f) for c in range(len(cells))]
    active = [i for i, x in enumerate(present) if x]
    variable = [c for c in active if present[c] != full]
    assert len(active) == 140 and len(variable) == 119
    pairs = list(combinations(range(45), 2))
    containing = {p: [i for i in active if set(p) <= set(cells[i])] for p in pairs}
    # Signed indices +v and -v are disjoint in this list. A set bit means
    # that the corresponding literal is known to be true in that row.
    fixed = [0] * (2 * 4544 + 1)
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
    assert number == 3810 and len(db) - 1 == 204426 and splits[-1] == 617
    for column in [present[i] for i in variable] + [1 << j for j in range(len(families))]:
        number += 1
        fixed[number], fixed[-number] = column, full ^ column
    assert number == 4544
    # Deliberately omit all 706 cell guards, the disjunction and the
    # 12,438 choice guards. Preserve only their clause-number positions.
    db.extend([None] * (217571 + 1 - len(db)))
    print("PASS 615 substitutions, 204426 structural clauses, split counts", splits)
    return db, fixed, full


def replay(db, fixed, full, proof):
    assert proof and proof[-1]["clause"] == []
    skipped = 0
    for row in proof:
        lemma, hints = row["clause"], row["hints"]
        assert all(type(x) is int and 1 <= abs(x) <= 4544 for x in lemma)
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
    families=list(targets())
    assert len(families)==615
    db,fixed,full=specialize(cells_from_coordinates(),families)
    proof=read("proofs/cover_lrup.json")
    assert len(proof)==86659
    try:
        replay(db.copy(),fixed,full,[{"clause":[],"hints":[204427]}])
    except AssertionError:
        pass
    else:
        raise AssertionError("Unsupported conflict accepted")
    n=replay(db,fixed,full,proof)
    print("PASS",len(proof),"lemmas at",len(families),"fixed choices, final empty clause")
    print("PASS unsupported empty clause rejected, omitted hint visits",n)


if __name__=="__main__":
    main()
