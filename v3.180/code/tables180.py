"""Check inherited data, apply the new results and compare all five tables."""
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
    "boundary179.tsv": "be0df67298f808d7da2c766a19cdaa34cf181cfc3f033e58c83804b2b6c031bf",
    "five179.tsv": "654ee30b02f8929f70be58e6a92a4e0e5e6890a94f0e7ca17e4f7f4ee13c8dbf",
    "gap179.tsv": "9d4d16236b59f62eff49c0330b6aa6d3da9d17b688bf0c4375f33300cdb2b6df",
    "minimum163.txt": "ff6948101f905a8de94b435f5fcde56520cf979280254f3f4d7c2c881855fa4e",
    "seven179.tsv": "0b02d35a8719aa832cea0a8f01f87c273977b3649cbed5c939f4d748cc61b112",
}
LABELS = ["".join(c) for size in (1, 2) for c in combinations("12345", size)]
PAIRS = LABELS[5:]
EXCLUDED = "111222422422332"
# Stable IDs in seven179.tsv. The two coordinate checks are lift180.py and conic180.py.
IMPROVED = {
    13: ("100002222112212", "12,13,25,34,45", "14", "15", "lift"),
    16: ("100002222112212", "14,15,25,34,45", "12", "13", "lift"),
    47: ("210001222211220", "1,14,15,34,35", "13", "23", "conic"),
    48: ("210001222212021", "1,13,14,23,35", "15", "25", "conic"),
    49: ("210001222222110", "1,14,15,24,25", "13", "23", "conic"),
}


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
    source = read("gap179.tsv")
    assert len(source) == len({(r["n"], r["profile"]) for r in source}) == 456
    assert Counter(r["status"] for r in source) == dict(outside=404, retained=51, real=1)
    assert {r["profile"] for r in source if r["status"] == "real"} == {
        "111223322423322"}
    for r in source:
        n = int(r["n"])
        w, e = check_profile(n, r["profile"])
        assert 7*n - 3*sum(w.values()) == 6
        assert sum(w[i] for i in "12345") == int(r["A"])
        assert (int(r["A"]) < 5) == (r["status"] == "outside")
        assert sum(e.values()) == int(r["E"])
        assert ",".join(map(str, e.values())) == r["edges"]
        if r["profile"] == EXCLUDED:
            assert (n, r["A"], r["E"], r["status"]) == (15, "7", "4", "retained")
            assert w["34"] == w["35"] == 3 and e["34"] == e["35"] == 2

    def boundary(rows):
        return [r for r in rows if (r["n"], r["E"]) in {("12", "8"), ("15", "4")}]

    kept = [r for r in source if r["status"] in {"retained", "outside"}]
    assert len(kept) == 455 and boundary(kept) == read("boundary179.tsv")
    assert len(boundary(kept)) == 56
    out = [dict(r, status="real") if r["profile"] == EXCLUDED else r for r in kept]
    assert Counter(r["status"] for r in out) == dict(outside=404, retained=50, real=1)
    left = [r for r in out if r["status"] != "real"]
    assert Counter((int(r["n"]), r["status"]) for r in left) == {
        (12, "outside"): 191, (15, "outside"): 213, (15, "retained"): 50}
    counts = Counter((int(r["n"]), int(r["E"])) for r in left)
    assert counts == {(12, 8): 54, (12, 10): 57, (12, 12): 80, (15, 4): 1,
                      (15, 6): 12, (15, 8): 37, (15, 10): 165, (15, 12): 48}
    frontier = boundary(left)
    assert len(frontier) == 55 and len(left) == 454
    assert {r["profile"] for r in frontier if r["n"] == "15"} == {
        "111224422422330"}
    print("Gap six: verified 456 profiles, 455 inputs, excluded", EXCLUDED)
    print("Survivors: 454 (50 in scope, 404 outside), boundary: 55")
    print("Counts by (n,E):", sorted(counts.items()))
    return {"gap180.tsv": out, "boundary180.tsv": frontier}


def choice_tables():
    rows = read("five179.tsv")
    high = read("seven179.tsv")
    profiles = {r["profile"] for r in rows}
    assert len(profiles) == 196
    choices = set()
    for p in profiles:
        w, _ = check_profile(9, p)
        assert sum(w.values()) == 18
        available = [s for s in LABELS if w[s] >= 2]
        for group in combinations(available, 5):
            choices.add((p, ",".join(sorted(group))))
    assert len(choices) == len(rows) == 5166
    assert choices == {(r["profile"], r["observed"]) for r in rows}
    # The inherited IDs are stable. Do not renumber when a bound falls to six.
    prior = [r for r in rows if r["bound178"] != r["bound179"]]
    assert [int(r["id178"]) for r in prior] == [35, 40, 45, 46, 50]
    assert all((r["bound178"], r["bound179"]) == ("7", "6") for r in prior)
    assert [int(r["id178"]) for r in rows if r["id178"] != "-"] == list(range(1, 51))
    top = [r for r in rows if int(r["bound179"]) >= 7]
    assert len(top) == len(high) == 45
    lookup = {}
    by_id = {int(h["id"]): h for h in high}
    for r, h in zip(top, high, strict=True):
        i = int(h["id"])
        key = r["profile"], r["observed"]
        assert key == (h["profile"], h["observed"])
        assert r["id178"] == h["id"] and r["bound179"] == h["bound"]
        w, _ = check_profile(9, key[0])
        centers = [s for s in LABELS if w[s] >= 2 and s not in key[1].split(",")]
        assert centers == [h["a"], h["b"]] and all(w[s] == 2 for s in centers)
        if i in IMPROVED:
            assert (*key, *centers) == IMPROVED[i][:4]
            assert (h["bound"], h["case"]) == ("7", "paired")
        lookup[key] = i
    assert [int(h["id"]) for h in high if h["bound"] == "8"] == [2, 29, 30]
    assert Counter(h["case"] for h in high) == dict(paired=29, other=13, eight=3)
    remaining = [h for h in high if int(h["id"]) not in IMPROVED]
    assert len(remaining) == 40
    assert Counter(h["case"] for h in remaining) == dict(paired=24, other=13, eight=3)
    updated, changes = [], []
    for r in rows:
        p, obs = r["profile"], r["observed"]
        i = lookup.get((p, obs))
        method = IMPROVED[i][-1] if i in IMPROVED else "-"
        old = r["bound179"]
        new = "6" if i in IMPROVED else old
        updated.append(dict(profile=p, observed=obs, bound179=old, bound180=new,
                            id178=r["id178"], method=method))
        if old != new:
            changes.append(dict(id=str(i), profile=p, observed=obs, bound179=old,
                                bound180=new, a=by_id[i]["a"], b=by_id[i]["b"],
                                method=method))
    assert [int(r["id"]) for r in changes] == sorted(IMPROVED)
    assert {(r["profile"], r["observed"], r["bound180"]) for r in updated
            if int(r["bound180"]) >= 7} == {
        (h["profile"], h["observed"], h["bound"]) for h in remaining}
    before = Counter(int(r["bound179"]) for r in updated)
    after = Counter(int(r["bound180"]) for r in updated)
    assert before == {1: 1135, 2: 404, 4: 2814, 5: 172, 6: 596, 7: 42, 8: 3}
    assert after == {1: 1135, 2: 404, 4: 2814, 5: 172, 6: 601, 7: 37, 8: 3}
    cumulative = [sum(v for k, v in after.items() if k <= b) for b in (4, 5, 6, 7)]
    assert cumulative == [4353, 4525, 5126, 5163]
    small = {s.split()[0] for s in (DATA / "minimum163.txt").read_text("ascii").splitlines()}
    assert len(small) == 14 and small <= profiles
    subset = [r for r in updated if r["profile"] in small]
    assert len(subset) == 784 and all(r["bound179"] == r["bound180"] for r in subset)
    assert Counter(int(r["bound180"]) for r in subset) == {1: 183, 2: 39, 4: 562}
    print("Regenerated 5166 choices from 196 inherited profiles.")
    print("Bounds 7 to 6 at IDs:", sorted(IMPROVED))
    print("Counts by bound:", sorted(after.items()))
    print("Cumulative counts at bounds 4, 5, 6, 7:", cumulative)
    print("Remaining IDs: 40 (24 paired, 13 other, 3 eight).")
    print("Real multiplicity two: 14 profiles, 784 choices, unchanged.")
    return {"five180.tsv": updated, "seven180.tsv": remaining, "improvements180.tsv": changes}


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("--write", action="store_true", help="regenerate the five tables")
    args = parser.parse_args()
    for name, digest in HASHES.items():
        assert sha256((DATA / name).read_bytes()).hexdigest() == digest, name
    print("Verified SHA-256 of all five input files.")
    tables = {**gap_tables(), **choice_tables()}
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
