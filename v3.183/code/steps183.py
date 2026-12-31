"""Audit the forward transition rule in GST v3.183, Section 3.

This is an implementation check under the
local geometric rules, independent of the allocation and traversal searches.
Only the arguments supplied to step() are tested. In particular the extra
restriction at T for a missing label is imposed by the caller, not step().
"""

from pathlib import Path
from runpy import run_path

here = Path(__file__).resolve().parent
run_path(str(here / "limit.py"))
from collections import Counter
from itertools import combinations, permutations, product
import sys

sys.path.insert(0, str(here))
import real183 as forward

LABELS = "12345"


def subsets(labels, size):
    return map("".join, combinations(sorted(labels), size))


PAIRS = tuple(subsets(LABELS, 2))


def cases():
    yield "Z", "", ""
    for i in LABELS:
        for t in "SRW":
            yield t + i, "", ""
            # S has two cases according as the label belongs to K or not.
            if t == "S":
                yield t + i, i, ""
        for tri in subsets(LABELS.replace(i, ""), 3):
            for t in "FJ":
                yield t + i + tri, "", i
    for a in PAIRS:
        for t in "BCDXY":
            yield t + a, "", ""
        for b in PAIRS:
            if set(a).isdisjoint(b):
                yield "U" + a + b, "", ""
                if a < b:
                    yield "L" + a + b, "", ""
        for h in a:
            yield "T" + "".join(sorted(set(LABELS) - set(a))), "", h


def expected(order, u, psi, symbol, key, distinguished):
    """Reconstruct ranks by counting smaller labels after the event."""
    kind, a = symbol[0], symbol[1:]
    if kind == "Z":
        return order, -u, psi
    orders = dict.fromkeys(PAIRS, 0)

    def add(block, multiplicity):
        for edge in subsets(block, 2):
            orders[edge] += multiplicity

    if kind in "BCDXY":
        if u > 0 or set(a) not in (set(order[:2]), set(order[-2:])):
            return None
        k, l = dict(B=(1, 1), C=(2, 2), D=(2, 1), X=(3, 1), Y=(3, 2))[kind]
        add(a, k)
        add(set(LABELS) - set(a), l)
        pole_u, pole_psi = 1, l + (k - l)
    elif kind in "LU":
        k = 1 + (kind == "U")
        if u > 0 or {frozenset(a[:2]), frozenset(a[2:])} != {
            frozenset(order[:2]), frozenset(order[-2:])
        }:
            return None
        add(a[:2], k)
        add(a[2:], 1)
        pole_u, pole_psi = 1, k + 1
    elif kind == "T":
        if u < 0 and not (
            (set(order[:3]) == set(a) and distinguished == order[-1])
            or (set(order[2:]) == set(a) and distinguished == order[0])
        ):
            return None
        if u > 0 and set(order[1:4]) != set(a):
            return None
        add(a, 1)
        pole_u, pole_psi = 1, 3
    else:
        assert kind in "SRWFJ"
        i, extra = a[0], int(kind in "FJ")
        if i not in (order[0], order[-1]):
            return None
        eps = 1 if i == order[-1] else -1
        if kind == "S" and key and (u != 1 or psi != eps):
            return None
        if (kind == "R" or kind == "S" and u < 0) and psi != -eps:
            return None
        if kind in "WFJ" and psi != eps * u:
            return None
        if extra and max(map(order.index, a[1:])) - min(map(order.index, a[1:])) != 2:
            return None
        m = 1 + (kind in "WJ")
        pole_u = (m + extra) * (kind != "R")
        pole_psi = 3 * m + 3 * extra
        add(set(LABELS) - {i}, m)
        add(a[1:], 1)
    # Compare each of the ten differences independently and recover ranks.
    rank = dict.fromkeys(LABELS, 0)
    for (i, j), h in orders.items():
        bigger = i if (order.index(i) > order.index(j)) ^ (h % 2) else j
        rank[bigger] += 1
    assert sorted(rank.values()) == list(range(5))
    return "".join(sorted(LABELS, key=rank.get)), u * (-1)**pole_u, psi * (-1)**pole_psi


def main():
    inputs = tuple(cases())
    assert len(inputs) == len(set(inputs)) == 176
    counts, accepted = Counter(), Counter()
    for perm in permutations(LABELS):
        order = "".join(perm)
        for u, psi in product([1, -1], repeat=2):
            for t, key, weak in inputs:
                args = order, u, psi, t, key, weak
                x, y = expected(*args), forward.step(*args)
                assert x == y, (args, x, y)
                counts[t[0]] += 1
                accepted[t[0]] += x is not None
    assert counts.total() == 84480 and accepted.total() == 8400
    print("Event tested accepted rejected")
    for kind in sorted(counts):
        print(kind, counts[kind], accepted[kind], counts[kind] - accepted[kind])
    print("Total", counts.total(), accepted.total(), counts.total() - accepted.total())


if __name__ == "__main__":
    main()
