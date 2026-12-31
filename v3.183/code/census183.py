"""Check inherited data, apply the new results and compare the real profile tables."""

from pathlib import Path
from runpy import run_path

run_path(str(Path(__file__).resolve().with_name("limit.py")))

from argparse import ArgumentParser
from collections import Counter
from csv import DictReader, DictWriter
from hashlib import sha256
from io import StringIO
from itertools import combinations

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
HASHES = {
    "boundary182.tsv": "ecfb580959106d1eade328819e23a0e56a7a470ba5e41ed6c003d371fe6250a7",
    "five182.tsv": "a5220b5d302404da6761979ef91be3f8f0b236eef9ed9db837f5629e59a749d4",
    "gap182.tsv": "b47ae15d739d304175b0000cf09114fbf073c80c0c953261f9bdffa573a1953a",
    "minimum163.txt": "ff6948101f905a8de94b435f5fcde56520cf979280254f3f4d7c2c881855fa4e",
    "seven182.tsv": "9ad83b63455104fe59ee2c569497e1f6280d4c2287b66a4fb71eebb8da24dab0",
}
LABELS = ["".join(c) for size in (1, 2) for c in combinations("12345", size)]
PAIRS = LABELS[5:]


def read(name):
    with (DATA / name).open(encoding="ascii", newline="") as f:
        return list(DictReader(f, delimiter="\t"))


def check_profile(n, p):
    weights = dict(zip(LABELS, map(int, p), strict=True))
    # The marks shared by a difference are precisely those not separating i,j.
    edges = {
        ij: n - sum(w for s, w in weights.items() if len(set(ij).intersection(s)) != 1)
        for ij in PAIRS
    }
    assert min(edges.values()) >= 0
    return weights, edges


def gap_tables():
    source = read("gap182.tsv")
    assert len(source) == len({(r["n"], r["profile"]) for r in source}) == 453
    for r in source:
        n = int(r["n"])
        w, e = check_profile(n, r["profile"])
        assert 7 * n - 3 * sum(w.values()) == 6
        assert sum(w[i] for i in "12345") == int(r["A"])
        assert (int(r["A"]) < 5) == (r["status"] == "outside")
        assert sum(e.values()) == int(r["E"])
        assert ",".join(map(str, e.values())) == r["edges"]

    def boundary(rows):
        return [r for r in rows if int(r["E"]) == {12: 8, 15: 6}[int(r["n"])]]

    assert boundary(source) == read("boundary182.tsv")
    last = [r["profile"] for r in source if int(r["E"]) == 6]
    assert len(last) == 12
    remain = [last[i - 1] for i in (3, 5, 7, 10)]
    excluded = [x for x in last if x not in remain]
    for name in ("real183", "orders183"):
        log = (ROOT / f"results/{name}.log").read_text("ascii").splitlines()
        table = [l.split() for l in log if l[0].isdigit()]
        assert [l[0] for l in table] == excluded and all(l[-1] == "0" for l in table)
        assert all(int(l[4]) == int(l[5]) + int(l[6]) for l in table)
        assert [sum(map(int, col)) for col in list(zip(*table))[1:]] == [
            23493,
            1441,
            5940,
            3814,
            3094,
            720,
            0,
        ]
    kept = [r for r in source if r["profile"] not in excluded]
    print("At degree 15 and E=6:", *remain)
    assert Counter(r["status"] for r in kept) == dict(outside=404, retained=41)
    counts = Counter((int(r["n"]), int(r["E"])) for r in kept)
    assert counts == {
        (12, 8): 54,
        (12, 10): 57,
        (12, 12): 80,
        (15, 6): 4,
        (15, 8): 37,
        (15, 10): 165,
        (15, 12): 48,
    }
    print("After Theorem 3:", sorted(counts.items()))
    small = {
        v.split()[0] for v in (DATA / "minimum163.txt").read_text("ascii").splitlines()
    }
    sub = [r for r in read("five182.tsv") if r["profile"] in small]
    assert len(small) == 14 and len(sub) == 784
    assert Counter(int(r["bound182"]) for r in sub) == {1: 183, 2: 39, 4: 562}
    print(
        "Inherited real multiplicity two subset: 14 profiles, 784 choices, all bounds at most four."
    )
    return {"gap183.tsv": kept, "boundary183.tsv": boundary(kept)}


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="regenerate the two tables")
    args = parser.parse_args()
    for name, digest in HASHES.items():
        assert sha256((DATA / name).read_bytes()).hexdigest() == digest, name
    print("Verified SHA-256 of all five input files.")
    tables = gap_tables()
    for name, rows in tables.items():
        stream = StringIO(newline="")
        writer = DictWriter(
            stream, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n"
        )
        writer.writeheader()
        writer.writerows(rows)
        data = stream.getvalue().encode("ascii")
        path = ROOT / "results" / name
        if args.write:
            path.write_bytes(data)
        assert path.read_bytes() == data, name
        print(name, len(rows), "rows verified.")


if __name__ == "__main__":
    main()
