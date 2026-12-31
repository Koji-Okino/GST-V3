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
    "boundary178.tsv": "e25a1247275930c6507f21e6a99f70bb68b83303ccdb17ce8a27055ec1286d1b",
    "gap178.tsv": "1900059e36e8da9a0200ffa7575eab0f26f85be1b802b759f2e146ee89a1dfff",
    "seven178.tsv": "f25625f776d40e95ae0d489792ac7190845f11bfc9d5bed436662cff88f815dc",
    "five177.tsv": "dc85b3f3ca9dc5e2e8ad7b42a46ccf046da54b532ec1bff84e7cb84f2e9d4fdc",
    "minimum163.txt": "ff6948101f905a8de94b435f5fcde56520cf979280254f3f4d7c2c881855fa4e",
}
LABELS = ["".join(c) for size in (1, 2) for c in combinations("12345", size)]
PAIRS = LABELS[5:]
EXCLUDED = "111223322423322"
# Stable IDs of the five cases proved in this version. See seven179.py for incidences.
IMPROVED = {
    35: ("200001212222211", "1,15,23,24,34", "13", "25", "triples"),
    40: ("200002121122212", "1,14,24,34,45", "12", "25", "triples"),
    45: ("200002222122111", "1,12,13,24,25", "14", "15", "planes"),
    46: ("200002222122111", "1,14,15,24,25", "12", "13", "planes"),
    50: ("220000121211222", "1,2,34,35,45", "14", "23", "triples"),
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
    source = read("gap178.tsv")
    assert len(source) == len({(r["n"], r["profile"]) for r in source}) == 458
    assert Counter(r["status"] for r in source) == dict(outside=404, retained=52, real=2)
    assert {r["profile"] for r in source if r["status"] == "real"} == {
        "111132332332422", "111223412423331"}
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
            assert w["24"] == w["35"] == e["24"] == e["35"] == 2

    def boundary(rows):
        return [r for r in rows if (r["n"], r["E"]) in {("12", "8"), ("15", "4")}]

    kept = [r for r in source if r["status"] in {"retained", "outside"}]
    assert len(kept) == 456 and boundary(kept) == read("boundary178.tsv")
    out = [dict(r, status="real") if r["profile"] == EXCLUDED else r for r in kept]
    assert Counter(r["status"] for r in out) == dict(outside=404, retained=51, real=1)
    left = [r for r in out if r["status"] != "real"]
    assert Counter((int(r["n"]), r["status"]) for r in left) == {
        (12, "outside"): 191, (15, "outside"): 213, (15, "retained"): 51}
    counts = Counter((int(r["n"]), int(r["E"])) for r in left)
    assert counts == {(12, 8): 54, (12, 10): 57, (12, 12): 80, (15, 4): 2,
                      (15, 6): 12, (15, 8): 37, (15, 10): 165, (15, 12): 48}
    frontier = boundary(left)
    assert len(frontier) == 56
    assert {r["profile"] for r in frontier if r["n"] == "15"} == {
        "111222422422332", "111224422422330"}
    print("Gap six: verified 458 profiles, 456 inputs, excluded", EXCLUDED)
    print("Survivors: 455 (51 in scope, 404 outside), boundary: 56")
    print("Counts by (n,E):", sorted(counts.items()))
    return {"gap179.tsv": out, "boundary179.tsv": frontier}


def choice_tables():
    rows = read("five177.tsv")  # Bounds unchanged in v3.178.
    high = read("seven178.tsv")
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
    assert len(high) == 50
    top = [r for r in rows if int(r["bound177"]) >= 7]
    lookup = {}
    for i, (r, h) in enumerate(zip(top, high, strict=True), 1):
        key = r["profile"], r["observed"]
        assert key == (h["profile"], h["observed"])
        assert str(i) == h["id"] and r["bound177"] == h["bound"]
        w, _ = check_profile(9, key[0])
        centers = [s for s in LABELS if w[s] >= 2 and s not in key[1].split(",")]
        assert centers == [h["a"], h["b"]] and all(w[s] == 2 for s in centers)
        if i in IMPROVED:
            assert (*key, *centers) == IMPROVED[i][:4] and h["bound"] == "7"
        lookup[key] = i
    assert [int(h["id"]) for h in high if h["bound"] == "8"] == [2, 29, 30]
    assert Counter(h["case"] for h in high) == dict(paired=31, other=16, eight=3)
    remaining = [h for h in high if int(h["id"]) not in IMPROVED]
    assert len(remaining) == 45
    assert Counter(h["case"] for h in remaining) == dict(paired=29, other=13, eight=3)
    updated, changes = [], []
    for r in rows:
        p, obs = r["profile"], r["observed"]
        i = lookup.get((p, obs))
        method = IMPROVED[i][-1] if i in IMPROVED else "-"
        old = r["bound177"]
        new = "6" if i in IMPROVED else old
        updated.append(dict(profile=p, observed=obs, bound178=old, bound179=new,
                            id178=str(i) if i else "-", method=method))
        if old != new:
            changes.append(dict(id=str(i), profile=p, observed=obs, bound178=old,
                                bound179=new, a=high[i-1]["a"], b=high[i-1]["b"],
                                method=method))
    assert [int(r["id"]) for r in changes] == sorted(IMPROVED)
    assert {(r["profile"], r["observed"], r["bound179"]) for r in updated
            if int(r["bound179"]) >= 7} == {
        (h["profile"], h["observed"], h["bound"]) for h in remaining}
    before = Counter(int(r["bound178"]) for r in updated)
    after = Counter(int(r["bound179"]) for r in updated)
    assert before == {1: 1135, 2: 404, 4: 2814, 5: 172, 6: 591, 7: 47, 8: 3}
    assert after == {1: 1135, 2: 404, 4: 2814, 5: 172, 6: 596, 7: 42, 8: 3}
    cumulative = [sum(v for k, v in after.items() if k <= b) for b in (4, 5, 6, 7)]
    assert cumulative == [4353, 4525, 5121, 5163]
    small = {s.split()[0] for s in (DATA / "minimum163.txt").read_text("ascii").splitlines()}
    assert len(small) == 14 and small <= profiles
    subset = [r for r in updated if r["profile"] in small]
    assert len(subset) == 784 and all(r["bound178"] == r["bound179"] for r in subset)
    assert Counter(int(r["bound179"]) for r in subset) == {1: 183, 2: 39, 4: 562}
    print("Regenerated 5166 choices from 196 inherited profiles.")
    print("Bounds 7 to 6 at IDs:", sorted(IMPROVED))
    print("Counts by bound:", sorted(after.items()))
    print("Cumulative counts at bounds 4, 5, 6, 7:", cumulative)
    print("Remaining IDs: 45 (29 paired, 13 other, 3 eight).")
    print("Real multiplicity two: 14 profiles, 784 choices, unchanged.")
    return {"five179.tsv": updated, "seven179.tsv": remaining, "improvements179.tsv": changes}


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
