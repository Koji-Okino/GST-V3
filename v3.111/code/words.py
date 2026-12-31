"""Recount the input lists without importing the column or route modules.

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
    with (BASE / "data" / (name + ".tsv")).open(encoding="ascii", newline="") as f:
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


def inputs():
    groups = mark_lists()
    choices = {13: set(), 14: set()}
    for d in product(range(2), range(2), *([range(3)]*7)):
        if sum(d) not in choices:
            continue
        partial = {x for x,k in zip(LABELS[3:],d[3:]) if k==1}
        if any(partial <= m for m in groups[int(d[2]==1)]):
            choices[sum(d)].add("".join(map(str,d)))
    prior = {a["motion_" + LABELS] for a in table("remaining51")}
    check_file("remaining51",prior)
    assert len(choices[13]) == 67 and prior <= choices[13] and len(prior) == 51
    choices[13] = prior
    for n,ws in choices.items():
        assert {reflect(w) for w in ws} == ws
        print(n, "initial", len(ws), "classes", sum(w<=reflect(w) for w in ws))
    return choices


def render(ws):
    header="epsilon\tmotion_"+LABELS+"\tfull\trepresentative\n"
    body="".join("\t".join((str(int(w[2]=="1")),w,"".join(x for x,d in zip(LABELS,w)
                  if d=="2"),min(w,reflect(w))))+"\n" for w in sorted(ws))
    return header+body


if __name__=="__main__":
    for n,ws in inputs().items():
        print(sorted(w for w in ws if w<=reflect(w)))
