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
HASHES = {'boundary180.tsv': 'f56a4d4bd44baa9a9be7f047aa367dabd8e2fa979cf924a17338dad55a61dcb3', 'five180.tsv': 'c662dd5431e2b2a7f1a649ec66efe5d64cc05b85dd23ed0974c66366e24813cf', 'gap180.tsv': '05b98675172c9fdc57211ed99b4709753d9062914c06741bba871857588ee214', 'minimum163.txt': 'ff6948101f905a8de94b435f5fcde56520cf979280254f3f4d7c2c881855fa4e', 'seven180.tsv': 'e4bd8f575254bbde1874fc796992699f5f7e01ac647b6b572ab35525366e287f'}
LABELS = ["".join(c) for size in (1, 2) for c in combinations("12345", size)]
PAIRS = LABELS[5:]
def read(name):
    with (DATA / name).open(encoding="ascii", newline="") as f:
        return list(DictReader(f, delimiter="\t"))


def check_profile(n, p):
    weights = dict(zip(LABELS, map(int, p), strict=True))
    # The marks shared by a difference are precisely those not separating i,j.
    edges = {ij: n - sum(w for s, w in weights.items()
                         if len(set(ij).intersection(s)) != 1) for ij in PAIRS}
    assert min(edges.values()) >= 0
    return weights, edges


def gap_tables():
    source = read("gap180.tsv")
    assert len(source) == len({(r["n"], r["profile"]) for r in source}) == 455
    assert {r["profile"] for r in source if r["status"]=="real"} == {"111222422422332"}
    for r in source:
        n = int(r["n"])
        w, e = check_profile(n, r["profile"])
        assert 7*n - 3*sum(w.values()) == 6
        assert sum(w[i] for i in "12345") == int(r["A"])
        assert (int(r["A"]) < 5) == (r["status"] == "outside")
        assert sum(e.values()) == int(r["E"])
        assert ",".join(map(str, e.values())) == r["edges"]

    # Inherited status "real" denotes an exclusion over the reals.
    old = [r for r in source if r["status"] != "real"]
    def boundary(rows,e):
        return [r for r in rows if int(r["E"]) == {12:8,15:e}[int(r["n"])]]
    assert len(old) == 454 and boundary(old,4) == read("boundary180.tsv")
    assert [(r["profile"],r["n"],r["A"]) for r in old if int(r["E"])<=4] == [("111224422422330","15","7")]
    kept = [r for r in old if r["profile"]!="111224422422330"]
    assert Counter(r["status"] for r in kept)==dict(outside=404,retained=49)
    counts = Counter((int(r["n"]),int(r["E"])) for r in kept)
    assert counts == {(12,8):54,(12,10):57,(12,12):80,(15,6):12,(15,8):37,(15,10):165,(15,12):48}
    print("After Theorem 1:",sorted(counts.items()))
    small={v.split()[0] for v in (DATA/"minimum163.txt").read_text("ascii").splitlines()}
    sub=[r for r in read("five180.tsv") if r["profile"] in small]
    assert len(small)==14 and len(sub)==784
    assert Counter(int(r["bound180"]) for r in sub)=={1:183,2:39,4:562}
    print("Inherited real multiplicity two subset: 14 profiles, 784 choices, all bounds at most four.")
    return {"gap182.tsv":kept,"boundary182.tsv":boundary(kept,6)}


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
        writer = DictWriter(stream, fieldnames=list(rows[0]), delimiter="\t", lineterminator="\n")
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
