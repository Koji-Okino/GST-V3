"""Independently check the supplied five-record witnesses by exact linear algebra."""
from pathlib import Path
from runpy import run_path

# Use the adjacent file even with Python safe-path mode enabled.
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from collections import Counter
from csv import DictReader
from functools import cache
from itertools import combinations

from sympy import Matrix

root = Path(__file__).resolve().parents[1]
labels = tuple("12345") + tuple("".join(pair) for pair in combinations("12345", 2))
# Successive differences kill the constant vector in the five label coordinates.
delta = Matrix(4, 5, lambda i, j: int(i == j) - int(i + 1 == j))
point = {s: delta * Matrix([int(i in s) for i in "12345"]) for s in labels}


def table(relative, count):
    with (root / relative).open(encoding="ascii", newline="") as stream:
        rows = list(DictReader(stream, delimiter="\t"))
    result = {(r["profile"], r["observed"]): r for r in rows}
    assert len(result) == len(rows) == count
    return result


@cache
def rank(names):
    return Matrix.hstack(*(point[i] for i in sorted(names))).rank()


@cache
def projection(a, b):
    # Two independent forms vanishing on the line give its quotient map.
    center = Matrix.hstack(point[a], point[b])
    assert center.rank() == 2
    quotient = Matrix.hstack(*center.T.nullspace()).T
    image = {}
    for i in labels:
        u, v = quotient * point[i]
        image[i] = (u / v, 1) if v else (1, 0) if u else None
    return image


def check_mixed(a, b, x, s, k, outside):
    assert k in outside and len(outside) == 3
    # Repeat in every frame obtained by selecting an outside record.
    for t in sorted(outside):
        inverse = Matrix.hstack(point[x], point[t], point[b], point[a]).inv()

        def height(i):
            _, scale, r, l = inverse * point[i]
            assert scale
            return Matrix([r / scale, l / scale])

        vec = [height(i) - height(s) for i in sorted(outside - {k})]
        assert (Matrix.hstack(*vec).rank() == 2
                or any(sum(z == 0 for z in v) == 1 for v in vec))


def check_triples(a, b, x, s, evidence, records):
    groups = [set(item.split(",")) for item in evidence.split("/")]
    assert len(groups) == 2 and groups[0] != groups[1]
    for group in groups:
        assert len(group) == 3 and group <= records
        # The recorded triple must cut out exactly these three records on
        # a plane through a center and s which avoids the point x.
        for c in (a, b):
            on = group | {c, s}
            if (rank(frozenset(on)) == 3
                    and all(rank(frozenset(on | {j})) == 4
                            for j in (records - group) | {x})):
                break
        else:
            raise AssertionError("No supporting plane for the indicated triple")


def check(row, weights, records, old, new):
    method = row["method"]
    a, b, x, s, k = (row[j] for j in "abxsk")
    assert a != b and {a, b}.isdisjoint(records)
    assert {i for i in labels if weights[i] >= 2} == records | {a, b}
    assert weights[a] == weights[b] == 2 and rank(frozenset(records)) == 4
    proj = projection(a, b)
    groups = Counter()
    for i in labels:
        groups[proj[i]] += weights[i]
    assert groups.pop(None) == 4 and max(groups.values()) >= 4
    assert all(proj[i] is not None for i in records)
    light = {i for i in labels if weights[i] == 1}
    assert all(proj[i] is not None for i in light)
    meets = {i: {j for j in records if proj[i] == proj[j]} for i in light}

    if method == "shared":
        assert old in (5, 6, 8) and new == 4
    else:
        assert old == 8 and len(light) == 4
        for i in light:
            if len(meets[i]) == 1:
                assert all(rank(frozenset({i, c} | meets[i])) == 3 for c in (a, b))

    if method == "pending":
        assert (x, s, k) == ("-", "-", "-") and new == old
        return
    assert x != s and {x, s} <= light
    if method in ("shared", "distinct"):
        assert meets[x] == meets[s] == {k}
        centers = {c for c in (a, b) if rank(frozenset({c, x, s})) == 2}
        if method == "shared":
            assert len(centers) == 1
            assert all(rank(frozenset(centers | {i, k})) == 3 for i in (x, s))
        else:
            assert new == 7 and not centers
    elif method in ("mixed", "two-triples"):
        assert new == 7 and len(meets[x]) == 2 and len(meets[s]) <= 1
        assert proj[x] != proj[s]
        assert all(rank(frozenset({c, x, i})) == 3
                   for i in meets[x] for c in (a, b))
        if method == "mixed":
            assert meets[s] == {k}
            check_mixed(a, b, x, s, k, records - meets[x])
        else:
            check_triples(a, b, x, s, k, records)
    else:
        assert method == "collinear" and new == 8
        triple = frozenset({x, s, k})
        assert len(triple) == 3 and triple <= light and rank(triple) == 2
        assert all(not meets[i] and proj[i] == proj[x] for i in triple)
        assert all(rank(triple | {c}) == 3 for c in (a, b))


before = table("data/five174.tsv", 5166)
after = table("results/five175.tsv", 5166)
witnesses = table("results/witnesses175.tsv", 258)
assert before.keys() == after.keys()
assert witnesses.keys() == {key for key, row in after.items() if row["method"] != "-"}
totals, methods = Counter(), Counter()
for key, row in after.items():
    profile, observations = key
    weights = dict(zip(labels, map(int, profile), strict=True))
    records = set(observations.split(","))
    assert sum(weights.values()) == 18 and len(records) == 5
    assert observations == ",".join(sorted(records)) and all(weights[i] >= 2 for i in records)
    assert row["bound174"] == before[key]["bound174"]
    old, new = int(row["bound174"]), int(row["bound175"])
    totals[new] += 1
    if key in witnesses:
        assert witnesses[key]["method"] == row["method"]
        check(witnesses[key], weights, records, old, new)
        methods[row["method"]] += 1
    else:
        assert new == old < 8
assert methods == {"shared": 187, "distinct": 31, "mixed": 21,
                   "two-triples": 3, "collinear": 5, "pending": 11}
assert totals == {1: 1135, 2: 404, 4: 2423, 5: 392, 6: 562, 7: 234, 8: 16}
print("Successive differences: 5166 rows, 258 witnesses, 242 improvements, 16 retained at eight.")
