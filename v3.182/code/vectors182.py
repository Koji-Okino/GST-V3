"""Recover the witnesses for (17) and (24) by label differences alone.

Only the profile, observed labels and stable ID in five180.tsv seed the
calculation. The last checks compare its output to the distributed tables.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from csv import DictReader
from fractions import Fraction as F
from itertools import combinations

ROOT = Path(__file__).resolve().parents[1]
LABELS = "12345"
SPLITS = list(LABELS) + ["".join(x) for x in combinations(LABELS, 2)]
TRIPLES = {5, 6, 7, 8, 11, 12, 31, 33}
PAIRS = {1, 9, 32}


def read(path, field, ids):
    with (ROOT / path).open(encoding="utf-8", newline="") as stream:
        rows = [r for r in DictReader(stream, delimiter="\t")
                if r[field].isdigit() and int(r[field]) in ids]
    by_id = {int(r[field]): r for r in rows}
    assert len(rows) == len(ids) and by_id.keys() == ids
    return by_id


def recover(row):
    degree = dict(zip(SPLITS, map(int, row["profile"]), strict=True))
    records = row["observed"].split(",")
    assert len(set(records)) == 5 and all(degree[s] == 2 for s in records)
    a, b = (s for s in SPLITS if degree[s] == 2 and s not in records)
    h, = set(a) & set(b)
    u, = set(a) - set(b)
    v, = set(b) - set(a)
    p, q = sorted(set(LABELS) - set(a + b))

    # Work modulo constants by subtracting the q entry. The functional
    # chi(d) = d_h - d_u - d_v + d_q kills the two centers and [p].
    def diff(s, i):
        return int(i in s) - int(q in s)

    def chi(s):
        return diff(s, h) - diff(s, u) - diff(s, v)

    central, = (s for s in records if not diff(s, p))
    simple = [s for s in SPLITS if degree[s] == 1 and not diff(s, p)]
    assert chi(central) and len(simple) == 2

    def coords(s):
        # Basis [central], -[p], [b], [a]. Recompose all five entries.
        z = F(chi(s), chi(central))
        t = -diff(s, p)
        r = diff(s, v) - z * diff(central, v)
        w = diff(s, u) - z * diff(central, u)
        for i in LABELS:
            assert diff(s, i) == (z * diff(central, i) - t * diff(p, i)
                                  + r * diff(b, i) + w * diff(a, i))
        return z, t, r, w

    # Scale the last two basis vectors so the first simple has c = 1.
    z0, t0, r0, w0 = coords(simple[0])
    assert not t0 and z0 * r0 * w0
    scale_r, scale_w = r0 / z0, w0 / z0
    c = {}
    for s in simple:
        z, t, r, w = coords(s)
        assert not t and z * r * w
        c[s] = r / (z * scale_r)
        assert c[s] == w / (z * scale_w)
    assert len(set(c.values())) == 2 and c[simple[0]] == 1

    outside = {}
    for s in records:
        if s != central:
            z, t, r, w = coords(s)
            assert t
            outside[s] = z / t, r / (t * scale_r), w / (t * scale_w)
    return a, b, central, c, outside


def witnesses(c, outside):
    for simple, slope in c.items():
        for swap in (0, 1):
            # The translated origin is the repeated value at D2 and D4.
            groups = {}
            for split, (z, r, w) in outside.items():
                pair = (r - slope * z, w - slope * z)
                groups.setdefault(pair[::-1] if swap else pair, []).append(split)
            for (r0, w0), repeated in groups.items():
                if len(repeated) != 2:
                    continue
                rest = sorted((s, r - r0, w - w0) for (r, w), names in groups.items()
                              for s in names if s not in repeated)
                assert len(rest) == 2
                for (s1, r, w), (s3, rr, ww) in (rest, rest[::-1]):
                    order = ",".join((s1, repeated[0], s3, repeated[1]))
                    if r and not w and ww:
                        yield 17, simple, swap, order, (r, w, rr, ww)
                    if (r, w) == (rr, ww) and r * w * (r - w):
                        yield 24, simple, swap, order, (r, w, rr, ww)


def main():
    source = read("data/five180.tsv", "id178", TRIPLES | PAIRS)
    derived = {}
    for index, row in sorted(source.items()):
        a, b, central, c, outside = recover(row)
        solutions = sorted(witnesses(c, outside))
        assert {w[0] for w in solutions} == ({17} if index in TRIPLES else {24})
        eq, simple, swap, order, values = solutions[0]
        derived[index] = (a, b, central, simple, str(swap), order)
        print(f"ID {index} ({eq}) centers={a},{b} C={central} simple={simple} "
              f"swap={swap} D={order} D1,D3=" + ",".join(map(str, values)))

    improved = read("results/improvements182.tsv", "id", TRIPLES)
    remaining = read("results/seven182.tsv", "id", PAIRS)
    for index, result in derived.items():
        if index in TRIPLES:
            row = improved[index]
            assert result == tuple(row[k] for k in ("a", "b", "k", "simple", "swap", "order"))
        else:
            row = remaining[index]
            assert result[:3] == (row["a"], row["b"], row["k"])
            assert result[3] in row["simple"].split(",")
        for key in ("profile", "observed"):
            assert row[key] == source[index][key]
    print("Label differences verified (17) in 8 choices and (24) in 3 choices.")


if __name__ == "__main__":
    main()
