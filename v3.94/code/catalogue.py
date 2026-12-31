"""Rebuild five v3.94 tables. Run fibres.py separately for the path obstruction."""
import limit
from collections import Counter
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import sys

import moment
import second

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
RESULTS = ROOT / "results"
HASH = {
    "candidates.txt": "1fa159146950024f3607c032ca294f6d2e338ac8d8a0fb66bfaf19b3d4674fec",
    "survivors.txt": "6b20ce8bf3e3c2c5a3110a62a292ebd786e012a6f44c6fed2b11a12de1f235b3",
}
LABELS = list("12345") + ["".join(v) for v in combinations("12345", 2)]
LETTERS = "ABCDEFGHIJKLMNO"
PATH = "111001122212212"
PAIR = "110002112121223"


def read_table(name, raw):
    assert sha256(raw).hexdigest() == HASH[name], name
    return [tuple(line.split()) for line in raw.decode("ascii").splitlines()]


def read_records():
    return [json.loads(s) for s in (DATA / "moments.jsonl").read_text(encoding="ascii").splitlines()]


def arc(word):
    """The K-to-N arc containing F, oriented toward N."""
    t = word.upper()
    assert all(t.count(c) == 1 for c in "KNBCFG")
    prefix, suffix = t.split("K")
    a, b = (suffix + prefix).split("N")
    pos = a if "F" in a else b[::-1]
    assert all(c in pos for c in "BCFG")
    for c in "HI":
        assert all(pos[pos.index(k):].count(c) % 2 == 0 for k in "FG")
    return pos


def inputs(table, rows):
    assert len(table) == len(set(p for p, _, _ in table)) == 8
    assert len(rows) == len(set(rows)) == 872
    assert Counter(p for p, _ in rows) == {p: int(n) for p, q, n in table}
    for p, q, _ in table:
        d = sum(map(int, p[:5]))
        assert len(p) == 15 and sum(map(int, p)) == 19 and d in (2, 3)
        assert p[:5] == "1"*d + "0"*(5-d)
        assert all(1 <= int(k) <= 5-d for k in p[5:])
        residual = [9 - sum(int(m) for s, m in zip(LABELS, p)
                            if len(set(s) & set(e)) != 1) for e in LABELS[5:]]
        assert list(map(int, q)) == residual
        if d == 3:
            assert p == PATH and q == "2200020020"
            assert [e for e, m in zip(LABELS[5:], p[5:]) if m == "1"] == ["12","13","24","35"]
    path = {}
    for i, (p, w) in enumerate(rows, 1):
        assert w.startswith("A") and set(w) <= set(LETTERS + LETTERS.lower())
        assert all(int(m)-w.upper().count(c) in (0, 2) for c, m in zip(LETTERS, p))
        if p == PATH:
            path[i] = arc(w)
    assert len(path) == 134
    # Track the four sign exceptions explicitly. None is dropped here.
    odd = {i for i,s in path.items() if s[min(s.index("F"),s.index("G")):
                                          max(s.index("F"),s.index("G"))].count("M") % 2}
    assert odd == {794, 816, 854, 855}
    assert [(i, w) for i, (p, w) in enumerate(rows, 1) if p == PAIR] == [
        (101, "AjOgBhL"), (102, "AlHbGoJ")]
    assert rows[101][1] == "A" + rows[100][1][:0:-1].swapcase()
    return path


def tsv(*fields):
    return "\t".join(map(str, fields))


def certificate_table(records):
    labels = ["visible", "invisible", "outside"]
    lines = [tsv("representative", "profile", "word", "pole", "covered", *labels,
                 "products", "nonzero_weights", "uses_discriminant")]
    count, nonzero = Counter(), Counter()
    used = 0
    crossings = []
    for i,p,w,targets,r,V,pairs,weights in records:
        h = Counter()
        columns = 0
        for index, b in enumerate(V, 1):
            _, val, windows, _ = moment.split(p, w, r, b)
            outside = bool(windows and windows[0][0] < 0)
            tag = "visible" if val else "outside" if outside else "invisible"
            h[tag] += 1
            slots = 1 + int(outside)
            if outside:
                crossings.append((i, index, weights[columns:columns+2]))
            nonzero[tag] += sum(z != 0 for z in weights[columns:columns+slots])
            columns += slots
        assert columns == len(weights)
        count.update(h)
        extra = moment.setup(p, w, r, V)[3]
        deg = [sum(x*y for x,y in zip(col,weights)) for col in zip(*extra)]
        assert not any(deg[:4]) and all(x <= 0 for x in deg[4:])
        flag = int(any(deg[4:]))
        used += flag
        lines.append(tsv(i,p,w,r,len(targets),*(h[tag] for tag in labels),
                         len(pairs),sum(z != 0 for z in weights),flag))
    assert [count[tag] for tag in labels] == [1697, 415, 3]
    assert [nonzero[tag] for tag in labels] == [1217, 157, 2] and used == 95
    assert crossings == [(65, 7, [581400, 0]), (336, 6, [0, 9409680]), (336, 15, [0, 0])]
    return lines


def compute():
    table, rows = [read_table(name, (DATA/name).read_bytes()) for name in HASH]
    path = inputs(table, rows)
    print("Both v3.93 digests, 8 profiles, residual degrees and 872 signed orders verified.")
    print("134 path arcs contain B,C,F,G. Four odd M counts between F and G: 794,816,854,855.")
    print("The path exclusion uses the paper and the separate symbolic checks in fibres.py.")
    records = read_records()
    assigned, stats = moment.verify_all(rows, records)
    independent, repeated = second.verify_all(rows, records)
    assert assigned == independent and stats == repeated
    assert len(records) == 149 and len(assigned) == 568
    assert assigned[101] == assigned[102] == 101
    assert stats == {"quadratic": 95, "products": 17431}
    assert not set(assigned).intersection(path)
    certs = certificate_table(records)
    print("Both verifiers agree on 149 certificates for 568 orders, including rows 101 and 102.")
    print("2115 contrasts (1697 visible, 415 invisible without crossing, 3 crossing).")
    print("17431 strict products, 1376 nonzero moment weights, 95 discriminant corrections.")
    excluded = [tsv("input", "profile", "word", "method", "representative")]
    retained, rejected = [], []
    for i,(p,w) in enumerate(rows,1):
        if i in assigned:
            excluded.append(tsv(i,p,w,"moment",assigned[i]))
        elif i in path:
            excluded.append(tsv(i,p,w,"path","-"))
        else:
            retained.append((p,w))
            continue
        rejected.append((p,w))
    assert len(rejected) == 702 and len(retained) == 170
    assert set(retained).isdisjoint(rejected) and set(retained).union(rejected) == set(rows)
    remain = Counter(p for p,_ in retained)
    assert remain == {"110002112221222": 8, "110002122212122": 162}
    graphs = {"110002112221222": ["13", "14", "25"],
              "110002122212122": ["13", "24", "34"]}
    for p in remain:
        assert p[:5] == "11000" and p[5] == "2"
        assert sorted(p[5:]) == list("1112222222")
        assert [e for e,m in zip(LABELS[5:],p[5:]) if m=="1"] == graphs[p]
    counts = Counter(rows[i-1][0] for i in assigned)
    pathcounts = Counter(rows[i-1][0] for i in path)
    candidates = []
    flow = [tsv("profile","residual","input","moment","path","excluded","left")]
    for p,q,n in table:
        k = counts[p] + pathcounts[p]
        assert k + remain[p] == int(n)
        flow.append(tsv(p,q,n,counts[p],pathcounts[p],k,remain[p]))
        if remain[p]:
            candidates.append(" ".join((p,q,str(remain[p]))))
    print("\n".join(flow))
    print("Disjoint exclusions: 568 + 134 = 702. Retained: 8 + 162 = 170 in 2 profiles.")
    return {"candidates.txt": candidates, "survivors.txt": [" ".join(x) for x in retained],
            "excluded.tsv": excluded, "flow.tsv": flow, "certcheck.tsv": certs}


def encode(lines):
    return ("\n".join(lines)+"\n").encode("ascii")


def compare(folder, tables):
    for name, lines in tables.items():
        assert (folder/name).read_bytes() == encode(lines), name


if __name__ == "__main__":
    args = sys.argv[1:]
    if args and (len(args) != 2 or args[0] != "--export"):
        raise SystemExit("Usage: python3 -B code/catalogue.py [--export NEW_DIRECTORY]")
    tables = compute()
    if args:
        folder = Path(args[1])
        folder.mkdir()
        for name, lines in tables.items():
            (folder/name).write_bytes(encode(lines))
        print("Five tables exported.")
    else:
        compare(RESULTS, tables)
        print("All five archived tables match byte for byte.")
