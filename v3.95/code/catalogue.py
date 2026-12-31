"""Verify the v3.94 input, certificate coverage and seven v3.95 tables."""
import limit
from collections import Counter
from hashlib import sha256
from itertools import combinations
import json
from pathlib import Path
import sys

import enhanced
import logs
import logsecond
import moment
import second

ROOT = Path(__file__).resolve().parents[1]
DATA = ROOT / "data"
HASH = {
    "candidates.txt": "becefa2b7a8f8f28520de1c225ce78c31ff572c7dddd993dd49fc0ce20189cfc",
    "survivors.txt": "bc910ad919fe9b55a073eebf55794848acd5cfd2c572e4c84014a2f26583b442",
}
P, Q = "110002112221222", "110002122212122"


def table(name):
    raw = (DATA/name).read_bytes()
    assert sha256(raw).hexdigest() == HASH[name], name
    return [tuple(line.split()) for line in raw.decode("ascii").splitlines()]


def records(name):
    return [json.loads(s) for s in (DATA/name).read_text(encoding="ascii").splitlines()]


def tsv(*fields):
    return "\t".join(map(str, fields))


def inputs(rows, profiles):
    assert [(p, int(n)) for p, _, n in profiles] == [(P, 8), (Q, 162)]
    assert len(rows) == len(set(rows)) == 170
    assert Counter(p for p, _ in rows) == {p: int(n) for p, _, n in profiles}
    splits = [(i,) for i in range(5)] + list(combinations(range(5), 2))
    for p, residual, _ in profiles:
        degrees = list(map(int, p))
        assert len(degrees) == 15 and sum(degrees) == 19
        computed = [9-sum(d for d, S in zip(degrees, splits) if len(set(S) & set(e)) != 1)
                    for e in splits[5:]]
        assert list(map(int, residual)) == computed
    lookup = {row: i for i, row in enumerate(rows, 1)}
    groups = {}
    for i, (p, word) in enumerate(rows, 1):
        assert word.startswith("A") and set(word.upper()) <= set("ABCDEFGHIJKLMNO")
        moment.classes(p, word)
        words = moment.orbit(p, word)
        assert words == second.images(p, word)
        members = sorted(lookup[p, w] for w in words)
        assert i in members
        assert groups.setdefault(members[0], members) == members
    assert sorted(j for group in groups.values() for j in group) == list(range(1, 171))
    assert Counter(len(g) for g in groups.values()) == {4: 40, 2: 5}
    assert Counter(rows[k-1][0] for k in groups) == {P: 2, Q: 43}
    # Section 2 applies to these two representatives and every signed image.
    assert [rows[k-1][1] for k in groups if rows[k-1][0] == P] == ["AGJhLBJ", "AGJhNNLBJ"]
    return groups


def certificate_counts(certs):
    fields = ("visible invisible crossing extra samples used_samples weak strict_strict "
              "mixed weak_weak squares correction").split()
    output = [tsv("row", "word", "pole", *fields)]
    total = Counter()
    for i, p, w, _, r, V, X, W, pairs, weights, squares in sorted(certs):
        counts = Counter(extra=len(X), weak=len(W), squares=len(squares))
        for b in V:
            _, a, arcs, _ = moment.split(p, w, r, b)
            crossing = arcs and arcs[0][0] < 0
            counts["visible" if a else "crossing" if crossing else "invisible"] += 1
        _, strict, _, cols, _ = moment.setup(p, w, r, V)
        cursor = len(cols)
        assert cursor == len(V) + counts["crossing"]
        # Extend the coefficient rows for tau and the hidden discriminants.
        hidden = [c for c, d in moment.classes(p, w).items() if d-w.upper().count(c) == 2]
        for b in X:
            factors, a, points = enhanced.extra_points(p, w, r, b)
            row = [4*a*z for z in b[:4]] + [-a*a*int(c in factors) for c in hidden]
            cols.extend([row]*len(points))
        counts["samples"] = len(cols)-cursor
        counts["used_samples"] = sum(bool(v) for v in weights[cursor:len(cols)])
        assert len(weights) == len(cols)+len(squares)
        v = [sum(wt*c for wt, c in zip(weights, col)) for col in zip(*cols)]
        assert not any(v[:4]) and all(x <= 0 for x in v[4:])
        counts["correction"] = int(any(v[4:]))
        for j, k, _ in pairs:
            kind = ("strict_strict" if k < len(strict) else
                    "mixed" if j < len(strict) else "weak_weak")
            counts[kind] += 1
        total.update(counts)
        output.append(tsv(i, w, r, *(counts[c] for c in fields)))
    assert [total[c] for c in fields] == [99, 28, 13, 3, 19, 3, 49, 1018, 129, 14, 6, 6]
    print("140 saturated contrasts (99 visible, 28 invisible, 13 crossing).")
    print("3 extra quadratics, 19 samples, 3 used. 49 weak comparisons.")
    print("1161 products (1018 strict-strict, 129 mixed, 14 weak-weak), 6 squares, 6 corrections.")
    return output


def endpoint_table(rows, methods):
    # At M=infinity read the finite chart from left to right with G before K.
    out = [tsv("row", "word", "chart", "order", "negative_A", "negative_G",
               "negative_K", "negative_B", "method")]
    before, after = Counter(), Counter()
    for i, (p, word) in enumerate(rows, 1):
        if p != Q:
            continue
        left, right = word.upper().split("M")
        chart = right + left
        if chart.index("K") < chart.index("G"):
            chart = chart[::-1]
        order = "".join(c for c in chart if c in "AGKB")
        neg = []
        for mark in "AGKB":
            preceding = chart[:chart.index(mark)]
            neg.append("".join(c for c in "FHIJLNO" if preceding.count(c) % 2) or "-")
        if order == "AGKB":
            assert neg == ["-"]*4
        before[order] += 1
        if methods[i] == "open":
            after[order] += 1
        out.append(tsv(i, word, chart, order, *neg, methods[i]))
    assert before == dict(AGKB=108, BAGK=24, GKBA=24, ABGK=2, BGKA=2, GKAB=2)
    assert after == dict(AGKB=80, BAGK=14, GKBA=14, ABGK=2, BGKA=2, GKAB=2)
    print("All seven monic quadratics are positive at A, G, K, B in all 108 AGKB orders.")
    print("Open chart counts: AGKB 80, BAGK 14, GKBA 14, ABGK 2, BGKA 2, GKAB 2.")
    return out


def compute():
    rows, profiles = table("survivors.txt"), table("candidates.txt")
    groups = inputs(rows, profiles)
    print("Both v3.94 digests, residual degrees and 170 signed orders verified.")
    print("Both orbit calculations agree on 2 + 43 classes. Section 2 excludes 8 orders.")
    linear = {i: k for k, members in groups.items() if rows[k-1][0] == P for i in members}
    certs, determinants = records("enhanced.jsonl"), records("logs.jsonl")
    quadratic, stats = enhanced.verify_all(rows, certs)
    assert (quadratic, stats) == second.verify_all(rows, certs)
    assert len(certs) == 9 and len(quadratic) == 36
    assert stats == dict(products=1161, comparisons=49, contrasts=140, extras=3,
                         squares=6, corrections=6)
    check = certificate_counts(certs)
    determinant = logs.verify(rows, determinants)
    assert determinant == logsecond.verify(rows, determinants)
    assert len(determinants) == 3 and len(determinant) == 12
    print("Two checks agree for 9 quadratic certificates and 3 determinant representatives.")
    assigned = {}
    methods = {i: "open" for i in range(1, len(rows)+1)}
    for name, subset in [("linear", linear), ("quadratic", quadratic), ("determinant", determinant)]:
        assert not assigned.keys() & subset.keys()
        assigned.update(subset)
        methods.update(dict.fromkeys(subset, name))
    assert Counter(methods.values()) == dict(linear=8, quadratic=36, determinant=12, open=114)
    orbits = [tsv("representative", "profile", "word", "size", "rows", "method")]
    for k, members in groups.items():
        assert all(methods[i] == methods[k] and assigned.get(i, k) == k for i in members)
        orbits.append(tsv(k, *rows[k-1], len(members), ",".join(map(str, members)), methods[k]))
    assert Counter(methods[k] for k in groups) == dict(linear=2, quadratic=9, determinant=3, open=31)
    excluded = [tsv("row", "profile", "word", "method", "representative")]
    opened = []
    for i, row in enumerate(rows, 1):
        if i in assigned:
            excluded.append(tsv(i, *row, methods[i], assigned[i]))
        else:
            opened.append(" ".join(row))
    assert len(excluded) == 57 and len(opened) == 114
    assert sorted([tuple(s.split()) for s in opened] + [rows[i-1] for i in assigned]) == sorted(rows)
    flow = [tsv("profile", "residual", "input", "linear", "quadratic", "determinant", "excluded", "left")]
    candidates = []
    for p, residual, n in profiles:
        counts = Counter(methods[i] for i, (q, _) in enumerate(rows, 1) if p == q)
        left = counts["open"]
        flow.append(tsv(p, residual, n, counts["linear"], counts["quadratic"],
                        counts["determinant"], int(n)-left, left))
        if left:
            candidates.append(f"{p} {residual} {left}")
    assert candidates == [Q + " 2202022000 114"]
    endpoints = endpoint_table(rows, methods)
    print("Disjoint partition: 8 + 36 + 12 excluded. 114 open orders in 31 classes.")
    tables = {"candidates.txt": candidates, "survivors.txt": opened, "flow.tsv": flow,
              "excluded.tsv": excluded, "orbits.tsv": orbits, "certcheck.tsv": check,
              "endpoints.tsv": endpoints}
    return {name: ("\n".join(lines)+"\n").encode("ascii") for name, lines in tables.items()}


if __name__ == "__main__":
    if len(sys.argv) == 1:
        for name, raw in compute().items():
            assert (ROOT/"results"/name).read_bytes() == raw, name
        print("All seven tables match byte for byte.")
    elif len(sys.argv) == 3 and sys.argv[1] == "--export":
        target = Path(sys.argv[2])
        tables = compute()
        target.mkdir()
        for name, raw in tables.items():
            (target/name).write_bytes(raw)
        print("Seven new tables written.")
    else:
        raise SystemExit("Usage: python3 -B code/catalogue.py [--export NEW_DIRECTORY]")
