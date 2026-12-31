"""Rebuild both Section 4 tables from the ordered real marks.

This check uses the 48 words and the sign rules (35)-(46). Neither support
module nor the table writer is imported. Table rows enter only at comparison.
"""
import limit
from collections import Counter
from itertools import product
from math import prod
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
MARKS = "AGKBq"


def sign(x):
    return (x > 0) - (x < 0)


def encode(values, order=MARKS):
    return "".join({1: "+", 0: "0", -1: "-"}[values[m]] for m in order)


def affine_chart(word):
    before, after = word.upper().split("M")
    line = after + before
    return line if line.index("G") < line.index("K") else line[::-1]


def signs(line, trial):
    positions = {m: line.index(m) for m in MARKS}
    order = "".join(sorted(MARKS, key=positions.get))

    def value(factors, at):
        # A monic factor contributes the product of signs of t minus its
        # marked roots. Unmarked quadratics are positive at the other marks.
        return prod(sign(positions[at] - k)
                    for letter in factors for k, root in enumerate(line)
                    if letter == root)

    # Place one affine zero in each gap and at each marked point.
    rising = [{m: sign(2 * order.index(m) - j) for m in MARKS}
              for j in range(-1, 10)]
    affine = rising + [{m: -v for m, v in a.items()} for a in rising]
    assert len(set(map(encode, affine))) == 20
    fixed = {m: sign(positions[m] - positions["q"]) for m in MARKS}
    lam = value("AB", "G")
    if lam * value("IL", "q") != -value("GJO", "q"):
        return
    if trial == "H":
        if value("KO", "q") != value("GL", "q"):
            return
        choices = product(rising, [fixed], rising, [fixed])
    else:
        delta = value("IJ", "G")
        if value("HI", "q") != -value("BGF", "q"):
            return
        if delta * value("J", "q") != -value("KI", "q"):
            return
        choices = product(rising, rising, [fixed], rising)

    for u, v, r, s in choices:
        if not u["K"] * v["G"]:
            continue
        if r["G"] != value("L", "G") * v["G"]:
            continue
        if s["K"] != value("I", "K") * u["K"]:
            continue
        if any(r[m] != s[m] for m in "AB"):
            continue
        c = {m: -value("GIL", m) * u[m] for m in "AB"}
        d = {m: -value("GIL", m) * v[m] for m in "AB"}
        c.update(G=-v["G"], K=-value("L", "K") * s["K"])
        d.update(G=value("I", "G") * r["G"], K=u["K"])
        if trial == "H":
            if r["q"] * value("KI", "q") != u["q"] * value("GN", "q"):
                continue
            d["q"] = -u["q"] * value("GNJ", "q")
            T = dict(G=-r["G"] * v["G"], K=-1, q=-lam * value("GJNAB", "q"))
        else:
            if s["q"] * value("GL", "q") != v["q"] * value("KO", "q"):
                continue
            c["q"] = -v["q"] * value("KOH", "q")
            d["q"] = 0
            if any(d[m] != delta * r[m] for m in MARKS):
                continue
            T = dict(G=-1, K=-s["K"] * r["K"], q=lam * value("HKOAB", "q"))
        # For H only, c(q) is unrestricted. Count an extension just once.
        if not any(all(test[m] == v0 for m, v0 in c.items()) for test in affine):
            continue
        if d not in affine or [T[m] for m in order if m in T] == [-1, 1, -1]:
            continue
        if trial == "H":
            data = f"u={encode(u)} r={encode(r)} c={encode(c, 'AGKB')}* d={encode(d)}"
        else:
            data = f"u={encode(u)} v={encode(v)} s={encode(s)}"
        yield order, data, "T=" + encode(T, "GKq")


def check(trial):
    cases = []
    rows = placements = 0
    lines = (ROOT / "data/survivors.txt").read_text("ascii").splitlines()
    assert len(lines) == 48
    for index, line in enumerate(lines, 1):
        word = affine_chart(line.split()[1])
        if trial in word:
            continue
        rows += 1
        for gap in range(len(word) + 1):
            placements += 1
            seq = word[:gap] + "q" + word[gap:]
            for result in signs(seq, trial):
                cases.append((str(index), seq, *result))
    kept = len(set(x[:2] for x in cases))
    totals = rows, placements, kept, len(cases)
    expected = (48, 384, 54, 70) if trial == "H" else (34, 266, 28, 80)
    assert totals == expected
    if trial == "N":
        assert sorted(int(x[0]) for x in cases if x[2] == "AqBGK") == [11, 26]
    path = ROOT / "results" / f"assignments_{trial}.tsv"
    recorded = path.read_text("ascii").splitlines()[1:]
    assert Counter("\t".join(x) for x in cases) == Counter(recorded)
    print(trial, "words / gaps / kept / assignments:", *totals)
    print("Assignments by order:", dict(sorted(Counter(x[2] for x in cases).items())))


if __name__ == "__main__":
    check("H")
    check("N")
    print("Both assignment multisets match, including the input row numbers.")
