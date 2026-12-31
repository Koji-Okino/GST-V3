"""Degree-four primitive rows and the two double quadratic splits.

Run python3 -B doubles.py [--export PATH]. The seven quadratic splits are
ordered F,H,I,J,L,N,O. Row entries in the five circuit columns follow the
order in 'remaining'. 'excluded_by' records only the degree-11 product test.
A dash leaves the pair undecided. This computation uses no realization.
"""
import limit
from argparse import ArgumentParser
from collections import Counter
from itertools import combinations, permutations
from math import gcd, prod
from pathlib import Path

PAIRS = "FGHIJKLMNO"
QUADRATICS = "FHIJLNO"
LABELS = dict(zip(PAIRS, combinations(range(1, 6), 2)))
LABELS.update(A=(1,), B=(2,))


def indicator(mark):
    """Use the block away from 5 and omit its final (zero) component."""
    side = LABELS[mark]
    return tuple(int((i in side) != (5 in side)) for i in range(1, 5))


def dot(u, v):
    assert len(u) == len(v)
    return sum(a*b for a, b in zip(u, v))


def det(rows):
    n = len(rows)
    assert all(len(r) == n for r in rows)
    total = 0
    for p in permutations(range(n)):
        inv = sum(p[i] > p[j] for i, j in combinations(range(n), 2))
        total += (-1)**inv * prod(r[j] for r, j in zip(rows, p))
    return total


def primitive_null(rows):
    """Signed maximal minors of n+1 rows in n coordinates."""
    n = len(rows)-1
    assert all(len(r) == n for r in rows)
    raw = [(-1)**i * det(rows[:i]+rows[i+1:]) for i in range(n+1)]
    divisor = gcd(*raw)
    if not divisor:
        return None
    if next(x for x in raw if x) < 0:
        divisor = -divisor
    v = tuple(x//divisor for x in raw)
    assert gcd(*v) == 1 and next(x for x in v if x) > 0
    assert all(dot(v, col) == 0 for col in zip(*rows))
    return v


def weight(marks):
    return sum(1 + (x in QUADRATICS) for x in marks)


def degree_eleven():
    # For a form beta*(a.F) - m*alpha the value at a pair root C
    # is (a.e_C - m)*beta*c_C. At M the normalized unit c_M is 1.
    forms = (
        ("W1",     (1,0,0,0), 1, "FGHLNO"),
        ("W2",     (0,1,0,0), 1, "FIJKNO"),
        ("Theta3", (1,1,0,1), 2, "FHIKLO"),
        ("Theta4", (1,1,1,0), 2, "FGIJLN"),
        ("W13",    (1,0,1,0), 1, "FHIJMN"),
        ("W24",    (0,1,0,1), 1, "FHJLMO"),
    )
    assert indicator("G") == (1,0,1,0)
    assert indicator("K") == (0,1,0,1)
    assert indicator("M") == (0,0,1,1)
    excluded = {}
    products = set()
    for name, a, m, expected in forms:
        value = {x: dot(a, indicator(x))-m for x in PAIRS}
        factors = "".join(x for x in PAIRS if value[x] == 0)
        assert factors == expected and weight(factors) == 11
        omitted = "".join(x for x in QUADRATICS if x not in factors)
        assert len(omitted) == 2 and omitted not in excluded
        products.add(factors)
        excluded[omitted] = name
        if name in ("W13", "W24"):
            mark = "G" if name == "W13" else "K"
            assert value[mark] == 1 and value["M"] == 0
            witness = f"value at {mark} = beta({mark})*c_{mark}"
        else:
            # Every factor here is finite monic. The cofactor
            # convention uses the negative of the original form.
            assert value["M"] == -1 and "M" not in factors
            witness = "[t^12] = -d, slope of (-form/product) = d"
        print(f"{name:6s} product {factors}, degree 11, {witness}, excludes {omitted}")
    # A double split supplies an extra root of each form via the
    # common factor of beta and alpha, if omitted from the product.
    # A nonzero degree-12 form cannot accommodate two such roots.
    assert set(excluded) == {"IJ", "HL", "JN", "HO", "LO", "IN"}

    # Exhaust the affine hyperplanes of weight at least 11. The ten
    # augmented indicators span dimension five. Any proper lower-rank
    # flat can be extended to one of rank four using these indicators.
    # The latter contains the new positive-weight points as well.
    aug = {x: indicator(x)+(1,) for x in PAIRS}
    assert any(det([aug[x] for x in s]) for s in combinations(PAIRS, 5))
    heavy = set()
    checked = 0
    for group in combinations(PAIRS, 4):
        checked += 1
        normal = primitive_null(list(zip(*(aug[x] for x in group))))
        if normal is None:
            continue
        factors = "".join(x for x in PAIRS if dot(normal, aug[x]) == 0)
        if weight(factors) >= 11:
            assert weight(factors) == 11
            heavy.add(factors)
    assert checked == 210 and heavy == products
    print("210 four-point sets checked. Exactly six affine hyperplanes have weight >= 11.")
    return excluded


def compute():
    assert det([indicator(x) for x in "ABGK"]) != 0
    assert weight(PAIRS) == 17 and weight(QUADRATICS) == 14
    # In the vertex argument each triple has rank two and weight five.
    assert set("AJO").isdisjoint("BHN")
    for triple in ("AJO", "BHN"):
        vectors = [indicator(x) for x in triple]
        assert weight(triple) == 5
        assert all(dot((1,1,-1), col) == 0 for col in zip(*vectors))
        assert any(det(list(cols)) for cols in combinations(list(zip(*vectors[:2])), 2))
    excluded = degree_eleven()
    records = [("doubles", "remaining", "c1", "c2", "c3", "c4", "c5",
                "support", "excluded_by")]
    counts = Counter()
    print("Doubles  Remaining  Primitive relation   Excluded by")
    for pair in combinations(QUADRATICS, 2):
        key = "".join(pair)
        keep = "".join(x for x in QUADRATICS if x not in pair)
        v = primitive_null([indicator(x) for x in keep])
        assert v is not None    # rank four, so the relation is unique up to scale
        support = "".join(x for x, c in zip(keep, v) if c)
        why = excluded.get(key, "-")
        counts[len(support), why == "-"] += 1
        records.append((key, keep, *v, support, why))
        print(f"{key:9s}{keep:11s}" + " ".join(f"{c:2d}" for c in v) + f"       {why}")
    assert len(records) == 22 and sum(counts.values()) == 21
    assert counts == {(4, False): 6, (4, True): 6, (5, True): 9}
    assert sum(n for (_, ok), n in counts.items() if ok) == 15
    print("21 rank-four tests passed. Six pairs excluded. Fifteen remain undecided.")
    for size in (4, 5):
        print(f"Support {size}: {counts[size, False]} excluded, {counts[size, True]} undecided.")
    return "".join("\t".join(map(str,row))+"\n" for row in records).encode("ascii")


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--export", type=Path, help="write the 21 data rows to a new TSV file")
    path = parser.parse_args().export
    table = compute()
    if path is not None:
        with path.open("xb") as output:
            output.write(table)
