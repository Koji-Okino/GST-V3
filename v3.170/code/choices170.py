"""Regenerate the six-record table from v3.169 and the twelve cases of six170."""
import limit
from collections import Counter
from csv import DictReader
from itertools import combinations
from pathlib import Path
from fiber167 import LABELS
from six170 import EXPECTED

ROOT = Path(__file__).resolve().parents[1]
RESULTS = ROOT / "results"


def rows(stem):
    with (RESULTS / (stem + ".tsv")).open(encoding="ascii", newline="") as f:
        return list(DictReader(f, delimiter="\t"))


def key(r):
    return r["profile"], r["observed"]


def table():
    old = rows("choices169")
    lifts = {key(r): j for j, r in enumerate(rows("lifts168"), 1)}
    assert len(lifts) == 18
    assert len(old) == len(set(map(key, old))) == 2016
    assert {key(r) for r in old if r["row168"] != "-"} == set(lifts)
    assert Counter(r["bound169"] for r in old) == {"1": 2004, "2": 12}
    assert len(EXPECTED) == 11 and 4 not in EXPECTED
    changed = set(EXPECTED) | {4}
    assert {key(r) for r in old if r["bound169"] == "2"} == {
        pair for pair, j in lifts.items() if j in changed}
    profiles = Counter(r["profile"] for r in old)
    assert len(profiles) == 196
    all_choices = set()
    for p in profiles:
        heavy = [e for e, w in zip(LABELS, map(int, p), strict=True) if w >= 2]
        assert sum(map(int, p)) == 18 and 7 <= len(heavy) <= 9
        all_choices.update((p, ",".join(c)) for c in combinations(sorted(heavy), 6))
    assert all_choices == set(map(key, old))
    minimum = (ROOT / "data" / "minimum163.txt").read_text(encoding="ascii")
    subset = [line.split()[0] for line in minimum.splitlines()]
    assert len(subset) == len(set(subset)) == 14
    assert all(profiles[p] == 28 for p in subset)
    assert sum(profiles[p] for p in subset) == 392

    lines = ["profile\tobserved\tbound169\trow168\targument170\tbound170"]
    arguments = Counter()
    for r in old:
        p, obs = key(r)
        j = lifts.get((p, obs))
        assert r["row168"] == str(j or "-")
        if j == 4:
            reason = "quartic_square"
        elif j in EXPECTED:
            reason = "conic_pencil"
        else:
            reason = "inherited"
        assert (r["argument169"] == "open") == (j in changed)
        arguments[reason] += 1
        lines.append("\t".join([p, obs, r["bound169"], r["row168"], reason, "1"]))
    assert arguments == {"inherited": 2004, "quartic_square": 1, "conic_pencil": 11}
    print("New bound-one rows in lifts168.tsv:", *sorted(changed))
    print("Arguments:", sorted(arguments.items()))
    print("All 2016 choices in 196 profiles have bound one.")
    print("Minimum profiles: 14 with 28 choices each, 392 in total.")
    return ("\n".join(lines) + "\n").encode("ascii")


if __name__ == "__main__":
    assert table() == (RESULTS / "choices170.tsv").read_bytes()
    print("All 2016 rows of choices170.tsv verified.")
