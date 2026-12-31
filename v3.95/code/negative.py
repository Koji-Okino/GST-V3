"""Reject altered in-memory records with both independent checkers.

The comparisons added at the end of W have no product referencing them.
Rejecting those changes therefore tests the order check itself.
"""
import limit
from copy import deepcopy
import json
from pathlib import Path
import enhanced
import second

DATA = Path(__file__).resolve().parents[1]/"data"
CHECKERS = (enhanced, second)


def reject(check, *args):
    try:
        check(*args)
    except (AssertionError, ValueError):
        return
    raise AssertionError("Accepted invalid data in "+check.__module__+"."+check.__name__)


def main():
    rows = [line.split() for line in (DATA/"survivors.txt").read_text(encoding="ascii").splitlines()]
    records = [json.loads(s) for s in (DATA/"enhanced.jsonl").read_text(encoding="ascii").splitlines()]
    original = {r[0]: r for r in records}
    baseline = enhanced.verify_all(rows, records)
    assert baseline == second.verify_all(rows, records)
    # Check that a valid redundant comparison and a positive rescaling are allowed.
    good = deepcopy(original[9])
    good[7].append([1, 2])
    for term in good[8]:
        term[2] *= 2
    good[9] = [2*m for m in good[9]]
    assert enhanced.verify_all(rows, [good]) == second.verify_all(rows, [good])
    print("Unchanged records, redundant ordered marks and positive rescaling passed.")
    count = 0

    def done(label):
        nonlocal count
        count += 1
        print("%02d rejected" % count, label)

    def coverage(label, change):
        group = [deepcopy(original[9])]
        change(group)
        for verifier in CHECKERS:
            reject(verifier.verify_all, rows, group)
        done(label)

    def local(line, label, change):
        item = deepcopy(original[line])
        change(item)
        # Skip the global row-identity check to exercise the local logic.
        for verifier in CHECKERS:
            reject(verifier.verify, item[1], item[2], *item[4:])
        done(label)

    coverage("wrong representative", lambda g: g[0].__setitem__(0, 10))
    coverage("wrong profile", lambda g: g[0].__setitem__(1, rows[0][0]))
    coverage("altered case in signed word", lambda g: g[0].__setitem__(2, "AFFMBKg"))
    coverage("incomplete orbit", lambda g: g[0][3].pop())
    coverage("row from another orbit", lambda g: g[0][3].append(34))
    coverage("duplicate certificate", lambda g: g.append(g[0]))

    local(9, "negative pole index", lambda a: a.__setitem__(4, -1))
    local(9, "pole past end of word", lambda a: a.__setitem__(4, len(a[2])))
    local(9, "one missing mark in each of two quadratics", lambda a: a.__setitem__(2, "AFHmBKg"))
    local(9, "excess mark on a linear split", lambda a: a.__setitem__(2, "AFFmmBKg"))
    local(9, "zero contrast", lambda a: a[5].__setitem__(0, [0]*5))
    local(9, "nonzero contrast sum", lambda a: a[5][0].__setitem__(0, 1))
    local(34, "unsaturated contrast in V", lambda a: a[5].append(a[6][0]))
    local(34, "extra contrast of residual degree zero", lambda a: a[6].append(a[5][0]))
    local(34, "extra contrast with invisible pole", lambda a: a[6].append(a[5][4]))
    local(34, "extra contrast with two forced intervals", lambda a: a[6].append(a[5][8]))

    local(9, "reverse of certified residual-root comparison", lambda a: a[7].append(a[7][0][::-1]))
    local(9, "reversed finite marks", lambda a: a[7].append([2, 1]))
    local(9, "trace used as a root position", lambda a: a[7].append([1, len(a[2])]))
    local(9, "self comparison", lambda a: a[7].append([1, 1]))
    local(9, "out-of-range root index", lambda a: a[7].append([1, 999]))

    local(9, "all strict terms removed", lambda a: a[8].clear())
    local(9, "weak products only", lambda a: a.__setitem__(8, [[25, 25, 1]]))
    local(9, "negative product index", lambda a: a[8][0].__setitem__(0, -1))
    local(9, "product index past end", lambda a: a[8][0].__setitem__(1, 999))
    local(9, "reversed product indices", lambda a: a[8].append([1, 0, 1]))
    local(9, "zero product weight", lambda a: a[8][0].__setitem__(2, 0))
    local(9, "negative product weight", lambda a: a[8][0].__setitem__(2, -1))
    local(9, "wrong positive product weight", lambda a: a[8][0].__setitem__(2, 5))
    local(9, "uncancelled seventh coefficient", lambda a: a[9].__setitem__(0, 1))
    local(9, "missing multiplier", lambda a: a[9].pop())
    local(9, "negative last endpoint multiplier", lambda a: a[9].__setitem__(4, -1))
    local(9, "negative first endpoint multiplier", lambda a: a[9].__setitem__(5, -1))
    # Row 10 has zero crossing multipliers and strictly negative correction
    # coefficients. Negating all its moment weights preserves tau cancellation.
    local(10, "wrong discriminant sign", lambda a: a.__setitem__(9, [-x for x in a[9]]))
    local(34, "negative extra evaluation weight", lambda a: a[9].__setitem__(16, -1))
    local(53, "negative square weight", lambda a: a[9].__setitem__(-1, -1))
    local(53, "out-of-range square index", lambda a: a[10][0][0].__setitem__(0, 999))
    local(53, "empty square", lambda a: a[10][0].clear())
    local(53, "duplicate square index", lambda a: a[10][0].append(a[10][0][0]))
    local(53, "altered square coefficient", lambda a: a[10][0][0].__setitem__(1, 2))

    assert count == 40
    assert all(check.verify_all(rows, records) == baseline for check in CHECKERS)
    print("Both verifiers rejected all 40 changes. Unaltered controls passed again.")


if __name__ == "__main__":
    main()
