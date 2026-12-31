"""Verify the indicator pattern and regenerate the three record tables."""

from argparse import ArgumentParser
from collections import Counter
from csv import DictReader, DictWriter
from fractions import Fraction
from hashlib import sha256
from io import StringIO
from itertools import combinations, permutations
from pathlib import Path
from runpy import run_path

here = Path(__file__).resolve().parent
run_path(str(here / "limit.py"))
root = here.parent
labels = "1 2 3 4 5 12 13 14 15 23 24 25 34 35 45".split()
improved = [1, 9, 32]


def read(name, digest):
    raw = (root / "data" / name).read_bytes()
    assert sha256(raw).hexdigest() == digest
    return list(DictReader(StringIO(raw.decode("ascii")), delimiter="\t"))


def det(cols):
    total = 0
    for perm in permutations(range(4)):
        term = (-1) ** sum(i > j for i, j in combinations(perm, 2))
        for col, j in zip(cols, perm, strict=True):
            term *= col[j]
        total += term
    return total


def v(s):
    return [int(i in s) - int("1" in s) for i in "2345"]


def pattern(row):
    k = row["k"]
    outer = [d for d in row["observed"].split(",") if d != k]
    assert len(outer) == 4
    cols = list(map(v, [k, outer[-1], row["b"], row["a"]]))
    assert det(cols)

    def coords(s):
        return [det(cols[:j] + [v(s)] + cols[j + 1 :]) for j in range(4)]

    simple = row["simple"].split(",")
    weight = dict(zip(labels, map(int, row["profile"]), strict=True))
    assert len(set(simple)) == 2 and all(weight[s] == 1 for s in simple)
    x, y, j, h = coords(simple[0])
    assert not y and x * j * h

    def normalized(s):
        z, y, r, w = coords(s)
        return z, y, Fraction(r * x, j), Fraction(w * x, h)

    data = []
    for s in outer:
        z, y, r, w = normalized(s)
        assert y
        data.append((Fraction(z, y), r / y, w / y))
    cs = []
    for s in simple:
        z, y, r, w = normalized(s)
        assert not y and r == w and z * r
        cs.append(r / z)
    assert cs[0] != cs[1]
    for index, c in enumerate(cs):
        pairs = [(r - c * z, w - c * z) for z, r, w in data]
        for order in permutations(range(4)):
            a, b, d, e = (pairs[i] for i in order)
            r, w = a[0] - b[0], a[1] - b[1]
            if b == e and a == d and r * w * (r - w):
                return simple[index], ",".join(outer[i] for i in order), r, w
    return None


def check():
    rows = read(
        "five182.tsv", "a5220b5d302404da6761979ef91be3f8f0b236eef9ed9db837f5629e59a749d4"
    )
    high = read(
        "seven182.tsv", "9ad83b63455104fe59ee2c569497e1f6280d4c2287b66a4fb71eebb8da24dab0"
    )
    profiles = {r["profile"] for r in rows}
    assert len(profiles) == 196
    choices = set()
    for p in profiles:
        weight = dict(zip(labels, map(int, p), strict=True))
        assert sum(weight.values()) == 18
        for record in combinations([s for s in labels if weight[s] >= 2], 5):
            choices.add((p, ",".join(sorted(record))))
    assert len(choices) == len(rows) == 5166
    assert {(r["profile"], r["observed"]) for r in rows} == choices
    top = [r for r in rows if int(r["bound182"]) >= 7]
    assert len(top) == len(high) == 32
    assert Counter(t["case"] for t in high) == {"paired": 16, "other": 13, "eight": 3}
    changed = []
    for r, t in zip(top, high, strict=True):
        assert (r["profile"], r["observed"], r["bound182"], r["id178"]) == (
            t["profile"],
            t["observed"],
            t["bound"],
            t["id"],
        )
        if t["case"] != "paired":
            continue
        indices = t["observed"].split(",") + [t["a"], t["b"]]
        assert sorted(indices) == sorted(
            s for s, w in zip(labels, t["profile"]) if w == "2"
        )
        witness = pattern(t)
        if witness is None:
            continue
        assert t["bound"] == "7"
        name, order, r, w = witness
        print("ID", t["id"], "C", t["k"], "simple", name, "order", order, "r,w", r, w)
        changed.append(
            dict(
                id=t["id"],
                profile=t["profile"],
                observed=t["observed"],
                bound182=t["bound"],
                bound183="6",
                a=t["a"],
                b=t["b"],
                k=t["k"],
                simple=name,
                order=order,
                r=str(r),
                w=str(w),
            )
        )
    assert [int(t["id"]) for t in changed] == improved
    new = []
    for r in rows:
        flag = r["id178"] in {str(i) for i in improved}
        new.append(
            dict(
                profile=r["profile"],
                observed=r["observed"],
                bound182=r["bound182"],
                bound183="6" if flag else r["bound182"],
                id178=r["id178"],
                method="cubic" if flag else "-",
            )
        )
    remaining = [r for r in high if int(r["id"]) not in improved]
    assert len(remaining) == 29
    assert Counter(t["case"] for t in remaining) == {"paired": 13, "other": 13, "eight": 3}
    assert [int(t["id"]) for t in remaining if t["bound"] == "8"] == [2, 29, 30]
    assert [r["id178"] for r in new if int(r["bound183"]) >= 7] == [
        t["id"] for t in remaining
    ]
    counts = Counter(int(r["bound183"]) for r in new)
    assert counts == {1: 1135, 2: 404, 4: 2814, 5: 172, 6: 612, 7: 26, 8: 3}
    assert sum(n for b, n in counts.items() if b <= 6) == 5137
    print("196 profiles, 5166 choices, 16 paired cases, 3 improvements.")
    print("Counts by bound:", sorted(counts.items()))
    print("At most six: 5137. Remaining: 13 paired, 13 other, 3 at eight.")
    return {"five183.tsv": new, "seven183.tsv": remaining, "improvements183.tsv": changed}


if __name__ == "__main__":
    parser = ArgumentParser(allow_abbrev=False)
    parser.add_argument("--write", action="store_true")
    args = parser.parse_args()
    for name, rows in check().items():
        stream = StringIO(newline="")
        writer = DictWriter(
            stream, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)
        raw = stream.getvalue().encode("ascii")
        path = root / "results" / name
        if args.write:
            path.write_bytes(raw)
        assert path.read_bytes() == raw, name
        print(name, len(rows), "rows verified.")
