"""Recount the two motion lists without importing the column or route modules.

The signed orders and the insertion data are inherited inputs. We check their
use in (5) of v3.105, not the derivation of the earlier sign restrictions.
"""
import limit
from collections import Counter
from csv import DictReader
from itertools import product
import json
from pathlib import Path

BASE = Path(__file__).resolve().parents[1]
LABELS = "ABFHIJLNO"


def table(name):
    with (BASE / "results" / (name + ".tsv")).open(encoding="ascii", newline="") as f:
        return list(DictReader(f, delimiter="\t"))


def marked(order):
    assert all(order.count(x) in (0, 2) for x in LABELS[2:])
    return frozenset(x for x in LABELS[2:] if x in order)


def mark_lists():
    orders = []
    for line in (BASE / "data/survivors.txt").read_text("ascii").splitlines():
        left, right = line.split()[1].upper().split("M")
        order = right + left
        if order.index("K") < order.index("G"):
            order = order[::-1]
        orders.append(order)
    assignments = table("f_assignments")
    assert len(orders) == 48 and len(assignments) == 212
    assert len({tuple(a.values()) for a in assignments}) == 212
    for a in assignments:
        t, gap = int(a["row"]), int(a["gap"])
        assert 1 <= t <= 48 and 0 <= gap <= len(orders[t-1])
        w = orders[t-1]
        assert w[:gap] + "q" + w[gap:] == a["order"]
    groups = [set(map(marked, orders)), {marked(a["order"]) for a in assignments}]
    for g, expected in zip(groups, [("IL","IO","LN","NO"), ("IO","LN")], strict=True):
        assert {s for s in g if not any(s < t for t in g)} == set(map(frozenset, expected))
    assert [len(g) for g in groups] == [9, 7]
    return groups


def reflect(w):
    # ABFHIJLNO -> BAFJLHION
    return "".join(w[t] for t in (1,0,2,5,6,3,4,8,7))


def check_file(name, words):
    rows = table(name)
    actual = {(a["motion_" + LABELS], a["epsilon"], a["full"], a["representative"]) for a in rows}
    expected = {(w, str(int(w[2]=="1")), "".join(x for x,v in zip(LABELS,w) if v=="2"),
                 min(w,reflect(w))) for w in words}
    assert len(rows) == len(words) and actual == expected


def main():
    marks = mark_lists()
    print("Checked 48 orders and 212 assignments. Mark sets: 9 and 7.")
    words = {12:set(), 13:set()}
    # A moving double root takes the sole digit 1 permitted on F.
    for v in product(range(2), range(2), *([range(3)]*7)):
        n = sum(v)
        if n not in words:
            continue
        partial = {x for x,b in zip(LABELS[3:],v[3:]) if b==1}
        if any(partial <= s for s in marks[int(v[2]==1)]):
            words[n].add("".join(map(str,v)))
    for n, count, classes in [(12,140,74),(13,67,34)]:
        assert len(words[n]) == count
        assert {reflect(w) for w in words[n]} == words[n]
        assert sum(w<=reflect(w) for w in words[n]) == classes
    incoming = {a["motion_"+LABELS] for a in table("remaining59")}
    assert incoming <= words[12] and len(incoming) == 59
    check_file("remaining59",incoming)
    check_file("initial13",words[13])
    print("12 roots: 140 initial words in 74 classes. The 59 inherited words are a subset.")
    print("13 roots: all 67 initial words in 34 classes agree with initial13.tsv.")
    for n, first, name in [(12,incoming,"routes"), (13,words[13],"routes13")]:
        reps = set(json.loads((BASE / ("data/"+name+".json")).read_text("ascii")))
        assert reps <= {w for w in first if w<=reflect(w)}
        left = first - reps - {reflect(w) for w in reps}
        if n == 12:
            assert left == {"112202022","011222112","101212221"}
            print("12 roots after the 30 certificates: 112202022, 011222112 and 101212221.")
        else:
            check_file("remaining51",left)
            assert len(left)==51 and sum(w<=reflect(w) for w in left)==26
            assert {w for w in left if w==reflect(w)}=={"001222222"}
            def tally(W):
                return Counter((int(w[2]=="1"),w.count("2")) for w in W)
            assert tally(words[13]) == {(0,5):32,(0,6):18,(1,4):2,(1,5):14,(1,6):1}
            assert tally(left) == {(0,5):20,(0,6):16,(1,4):2,(1,5):12,(1,6):1}
            print("13 roots after the 8 certificates: 51 words, 26 classes, fixed word 001222222.")


if __name__ == "__main__":
    main()
