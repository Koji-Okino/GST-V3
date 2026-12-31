"""Determine the rank of four outside directions and update the record census."""

from argparse import ArgumentParser
from collections import Counter
from csv import DictReader, DictWriter
from hashlib import sha256
from io import StringIO
from itertools import combinations, permutations
from pathlib import Path
from runpy import run_path

here = Path(__file__).resolve().parent
run_path(str(here / "limit.py"))
root = here.parent
labels = "1 2 3 4 5 12 13 14 15 23 24 25 34 35 45".split()


def read(name, digest):
    raw = (root / "data" / name).read_bytes()
    assert sha256(raw).hexdigest() == digest
    return list(DictReader(StringIO(raw.decode("ascii")), delimiter="\t"))


def det(M):
    order = range(len(M))
    value = 0
    for perm in permutations(order):
        signed = (-1) ** sum(i > j for i, j in combinations(perm, 2))
        for i, j in enumerate(perm):
            signed *= M[i][j]
        value += signed
    return value


def outside(t):
    c,a,b = t["k"],t["a"],t["b"]
    obs = t["observed"].split(",")
    assert c in obs
    outer = [k for k in obs if k != c]
    assert len(outer) == 4
    weights = dict(zip(labels, map(int, t["profile"]), strict=True))
    assert sorted(obs + [a,b]) == sorted(k for k in labels if weights[k] == 2)
    # Indicators modulo constants. Append one constant row to the four original rows.
    rows = [[int(i in k) for i in "12345"] for k in outer]
    value = det(rows + [[1]*5])
    direct = [[row[i] - row[0] for i in range(1,5)] for row in rows]
    assert value == det(direct)
    return outer,value


def check():
    rows = read("five183.tsv","c1dc0cdad8e8824c88e30c3a6dbdabd2b5036b71d34c52f9bd85ea3916408e07")
    high = read("seven183.tsv","8e5fab0c4c61111ce649c5dc3d9f11fecb731c4c613f5f57110637dce39bc90d")
    profiles = {r["profile"] for r in rows}
    assert len(profiles) == 196
    choices = set()
    for p in profiles:
        weight = dict(zip(labels, map(int,p), strict=True))
        assert sum(weight.values()) == 18
        for record in combinations([s for s in labels if weight[s] >= 2], 5):
            choices.add((p, ",".join(sorted(record))))
    assert len(choices) == len(rows) == 5166
    assert {(r["profile"],r["observed"]) for r in rows} == choices
    top = [r for r in rows if int(r["bound183"]) >= 7]
    assert len(top) == len(high) == 29
    assert Counter(t["case"] for t in high) == {"paired":13,"other":13,"eight":3}
    tested = []
    for r,t in zip(top, high, strict=True):
        assert tuple(r[k] for k in ("profile","observed","bound183","id178")) == tuple(
            t[k] for k in ("profile","observed","bound","id"))
        if t["case"] != "paired":
            continue
        assert t["bound"] == "7"
        outer,value = outside(t)
        tested.append(dict(id=t["id"], profile=t["profile"], observed=t["observed"],
                           central=t["k"], outside=",".join(outer), determinant=str(value),
                           bound183="7",bound184="7" if value else "6"))
    changed = [t["id"] for t in tested if t["bound184"] == "6"]
    assert list(map(int, changed)) == [17,18,20,26,27,28,34]
    print("Outside determinants:", [(int(t["id"]),int(t["determinant"])) for t in tested])
    new = []
    for r in rows:
        flag = r["id178"] in changed
        if flag:
            assert r["bound183"] == "7"
        new.append(dict(profile=r["profile"], observed=r["observed"], bound183=r["bound183"],
                        bound184="6" if flag else r["bound183"], id178=r["id178"],
                        method="outside" if flag else "-"))
    left = [t for t in high if t["id"] not in changed]
    assert [int(r["id"]) for r in left if r["case"] == "paired"] == [19,21,22,23,24,25]
    assert [int(r["id"]) for r in left if r["bound"] == "8"] == [2,29,30]
    assert Counter(t["case"] for t in left) == {"paired":6,"other":13,"eight":3}
    assert [t["id"] for t in left] == [r["id178"] for r in new if int(r["bound184"]) >= 7]
    counts=Counter(int(r["bound184"]) for r in new)
    assert counts == {1:1135,2:404,4:2814,5:172,6:619,7:19,8:3}
    assert sum(v for k,v in counts.items() if k<=6) == 5144
    print("196 profiles, 5166 choices, 13 paired cases, 7 improvements.")
    print("Counts by bound:",sorted(counts.items()))
    print("At most six: 5144. Remaining: 6 paired, 13 other, 3 at eight.")
    return {"five184.tsv":new,"seven184.tsv":left,"outside184.tsv":tested}


if __name__ == "__main__":
    parser = ArgumentParser(allow_abbrev=False)
    parser.add_argument("--write",action="store_true")
    args = parser.parse_args()
    for name,rows in check().items():
        stream = StringIO(newline="")
        writer = DictWriter(stream,fieldnames=list(rows[0]),delimiter="\t",lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
        raw = stream.getvalue().encode("ascii")
        path = root / "results" / name
        if args.write:
            path.write_bytes(raw)
        assert path.read_bytes() == raw, name
        print(name,len(rows),"rows verified.")
