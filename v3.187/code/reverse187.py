"""Reverse check of the eight exclusions at n=15, E=8.

Adapted from orders183.py, GST v3.183, Section 3 (DOI 10.5281/zenodo.25741498).

Run beside limit.py.  The reverse search starts from raw profiles.
Compare the output tables only after the search. The local mathematical rules are the same as in the paper.
Labels, subsets and orders are bit masks. Traversal is backwards.
"""

from pathlib import Path
from runpy import run_path

run_path(str(Path(__file__).resolve().with_name("limit.py")))
from collections import Counter, defaultdict
from fractions import Fraction as Rat
from functools import cache
from itertools import combinations, permutations, product

LABELS = tuple(1 << i for i in range(5))
EDGES = tuple(i | j for i, j in combinations(LABELS, 2))
ALL = 31
ORD = dict(B=(1, 1), C=(2, 2), D=(2, 1), X=(3, 1), Y=(3, 2))
DUO = dict(L=(1, 1), U=(2, 1))
SING = dict(S=1, R=1, W=2, F=1, J=2)
POLES = set(ORD) | set(DUO)
FLEX = set("STZJ")
Z = ("Z", 0, 0)
ROWS = (7, 8, 11, 14, 15, 20, 21, 25)


def internal(group):
    return tuple(e for e in EDGES if e & group == e)


def all_allocations(profile):
    w = dict(zip(LABELS + EDGES, map(int, profile), strict=True))
    assert sum(w[i] for i in LABELS) == 5 and sum(w.values()) == 33
    # Start with fifteen copies of every edge and remove both blocks of
    # each split.  The resulting sorted list of eight units is partitioned.
    left = Counter({e: 15 for e in EDGES})
    for s, n in w.items():
        left.subtract({e: n for e in internal(s) + internal(ALL ^ s)})
    assert min(left.values()) >= 0 and left.total() == 8
    units = tuple(sorted(left.elements()))
    claims = defaultdict(list)

    def offer(k, a, b, used):
        if not Counter(used) <= left:
            return
        claims[min(used)].append(((k, a, b), tuple(used)))

    for a in EDGES:
        for k, (i, j) in ORD.items():
            if i > j:
                offer(k, a, 0, (a,) * (i - j))
        for b in EDGES:
            if not a & b:
                offer("U", a, b, (a, a, b))
                if a < b:
                    offer("L", a, b, (a, b))
        # a is now the complementary pair of a close triple
        tri = ALL ^ a
        offer("T", tri, 0, internal(tri))
        for h in LABELS:
            if h & a:
                for k in "FJ":
                    offer(k, h, tri, internal(tri))

    @cache
    def cover(rem):
        if not rem:
            return {()}
        out = set()
        for event, used in claims[rem[0]]:
            tail = list(rem)
            for e in used:
                if e not in tail:
                    break
                tail.remove(e)
            else:
                out.update(tuple(sorted((event,) + x)) for x in cover(tuple(tail)))
        return out

    for base in sorted(cover(units)):
        if w[1] == 0 and not any(k == "T" and not a & 1 for k, a, b in base):
            continue
        cap = w.copy()
        c = Counter(k for k, a, b in base)
        for k, a, b in base:
            if k in ORD:
                cap[a] -= ORD[k][1]
            if k in SING:
                cap[a] -= SING[k]
        if min(cap.values()) < 0:
            continue
        assert c["T"] + c["F"] + c["J"] <= 1
        budget = 1 + sum(c[k] for k in "TLUFJ") - c["Y"]
        if budget < 0:
            continue

        # Each action replaces exactly two B by a C or two S by a W,
        # or replaces one S by an R.  Z fills the unused budget.
        def complete(i, credit, nc, nw, events):
            if i == len(cap):
                yield tuple(sorted(events + (Z,) * credit))
                return
            a = (LABELS + EDGES)[i]
            size = cap[a]
            if a in LABELS:
                if size == 2 and nw:
                    yield from complete(i + 1, credit, nc, nw - 1, events + (("W", a, 0),))
                for r in range(min(credit, size) + 1):
                    more = (("R", a, 0),) * r + (("S", a, 0),) * (size - r)
                    yield from complete(i + 1, credit - r, nc, nw, events + more)
            else:
                for cc in range(min(size // 2, credit, nc) + 1):
                    more = (("C", a, 0),) * cc + (("B", a, 0),) * (size - 2 * cc)
                    yield from complete(i + 1, credit - cc, nc - cc, nw, events + more)

        yield from complete(0, budget, budget, 2, base)


def multisets(weights, full):
    exceptional = [(k, a) for k, a, b in full if k in "TFJ"]
    assert len(exceptional) <= 1
    choices = [0]
    if exceptional:
        k, a = exceptional[0]
        if k == "T":
            choices = [i for i in LABELS if not (i & a)]
            if not weights[1]:
                assert 1 in choices
                choices = [1]
        else:
            choices = [a]
    bag = Counter(full)
    odd = tuple(t for t, n in bag.items() if n % 2)
    pairs = [(t, n // 2) for t, n in bag.items() if n >= 2]
    # First choose real copies of flexible events. Enumerate even
    # additions among the other events by bounded subset sums.
    others = [(t, n) for t, n in pairs if t[0] not in POLES]
    costly = [(t, n) for t, n in pairs if t[0] in POLES]
    initial = sum(t[0] in POLES for t in odd)

    def add_poles(i, needed, allowed, word):
        if i == len(costly):
            if needed <= 0:
                yield tuple(sorted(word))
            return
        t, n = costly[i]
        for count in range(min(n, allowed // 2) + 1):
            yield from add_poles(
                i + 1, needed - 2 * count, allowed - 2 * count, word + (t,) * (2 * count)
            )

    for weak in choices:
        key = sum(i for i in LABELS if weights[i] == 1 and i != weak)
        assert key
        if any(bag["R", i, 0] >= weights[i] for i in LABELS if i != weak and weights[i]):
            continue
        for selection in product(*(range(n + 1) for _, n in others)):
            word = odd + sum(((t,) * (2 * j) for (t, n), j in zip(others, selection)), ())
            free = sum(t[0] in FLEX for t in word)
            if free < initial:
                continue
            for real in add_poles(
                0, 2 * key.bit_count() - initial - free, free - initial, word
            ):
                if not any(t[0] == "R" for t in full):
                    if sum(t[0] in POLES for t in real) == sum(t[0] in FLEX for t in full):
                        continue
                yield key, weak, real


# A state consists of ten comparison bits and two sign bits.
U, PS = 1 << 10, 1 << 11
REV = U - 1
BITS = {e: 1 << j for j, e in enumerate(EDGES)}
ORDERS = {
    sum(BITS[i | j] for i, j in combinations(p, 2) if i > j): p
    for p in permutations(LABELS)
}
assert len(ORDERS) == 120


@cache
def toggle(event):
    k, a, b = event
    # Flip all and only comparisons whose local difference order is odd.
    flip = []
    pole = psi = 0
    if k in ORD:
        i, j = ORD[k]
        flip = [a] * (i % 2) + list(internal(ALL ^ a)) * (j % 2)
        pole, psi = 1, i
    if k in DUO:
        i, j = DUO[k]
        flip = [a] * (i % 2) + [b] * (j % 2)
        pole, psi = 1, i + j
    if k in SING:
        m = SING[k]
        for e in internal(ALL ^ a):
            if (m + int(e & b == e)) % 2:
                flip.append(e)
        pole, psi = (0 if k == "R" else m + int(bool(b))), 3 * m + 3 * bool(b)
    if k == "T":
        flip = internal(a)
        pole, psi = 1, 3
    if k == "Z":
        pole = 1
    return sum(BITS[e] for e in flip) | (U if pole % 2 else 0) | (PS if psi % 2 else 0)


@cache
def incoming(state, event, key, weak, missing):
    k, a, b = event
    order = ORDERS[state & REV]
    lo, hi = order[0], order[-1]
    up, ps = bool(state & U), bool(state & PS)
    if k in POLES:
        if up:
            return False
        ends = (lo | order[1], hi | order[-2])
        return a in ends and (not b or b in ends)
    if k in SING:
        if a not in (lo, hi):
            return False
        high = a == hi
        if k == "R":
            return high != ps
        if k == "S":
            if key & a:
                return up and ps == high
            return up or ps != high
        if b:
            out = ALL ^ (a | b)
            ends = (order[0], order[3]) if high else (order[1], order[4])
            if out not in ends:
                return False
        return ps == (high == up)
    if k == "T":
        if up:
            return lo | hi == ALL ^ a and (not missing or ps == (hi == weak))
        if missing:
            return False
        return (weak == lo and sum(order[2:]) == a) or (weak == hi and sum(order[:3]) == a)
    assert k == "Z"
    return True


def backward(key, weak, real, missing):
    first_label = key & -key
    anchor = ("S", first_label, 0)
    rest = Counter(real)
    assert rest.pop(anchor) == 1
    steps = tuple(rest)
    sizes = list(rest.values())
    # A negative incoming sign is compulsory at all positive poles.
    # Working backwards, each sign-changing event restores the opposite sign.
    pool = sum(n for t, n in rest.items() if t[0] in POLES | FLEX)
    required = sum(n for t, n in rest.items() if t[0] in POLES)
    history = [None] * len(real)
    assert pool % 2 == 1

    @cache
    def preceding(end):
        arcs = []
        for ix, t in enumerate(steps):
            start = end ^ toggle(t)
            if (start & REV) not in ORDERS:
                continue
            if incoming(start, t, key, weak, missing):
                arcs.append((ix, start, t[0] in POLES, t[0] in POLES | FLEX))
        return arcs

    def search(at, end, flips, need):
        if at == 0:
            assert end == target
            yield tuple(history)
            return
        for ix, start, fixed, changes in preceding(end):
            if sizes[ix] == 0:
                continue
            left = flips - changes
            # From just after the anchor, u starts negative.
            if need - fixed > (left + 1) // 2:
                continue
            sizes[ix] -= 1
            history[at] = (steps[ix], start)
            yield from search(at - 1, start, left, need - fixed)
            sizes[ix] += 1

    for order, labels in ORDERS.items():
        if labels[0] != first_label:
            continue
        history[0] = (anchor, order | U)
        target = (order | U) ^ toggle(anchor)
        end = (order ^ REV) | U | PS
        # The parity of every difference and sign is fixed by the multiset.
        par = end
        for t, n in rest.items():
            if n % 2:
                par ^= toggle(t)
        if par == target:
            yield from search(len(real) - 1, end, pool, required)
    preceding.cache_clear()


def samples(weights, full):
    """Recover the residues by summing actual label residues, not excesses."""
    balance = {i: Rat(15) for i in LABELS}
    triangle = 0
    for k, a, b in full:
        if k in ORD:
            h, j = ORD[k]
            for i in LABELS:
                balance[i] -= h if a & i else j
        elif k in DUO:
            h, j = DUO[k]
            for i in LABELS:
                balance[i] -= h if a & i else j if b & i else -Rat(h * j, h + j)
        elif k in "SRW":
            for i in LABELS:
                balance[i] -= -SING[k] if i == a else SING[k]
        elif k == "T":
            triangle = a
            for i in LABELS:
                if i & a:
                    balance[i] -= 1
        else:
            assert k == "Z"
    x = None
    if triangle:
        assert weights[1] == 0 and not triangle & 1
        x = 1 + balance[1]
        assert x < -2
        other = ALL ^ triangle ^ 1
        balance[other] -= 1 / x - 1
    return balance, x


def classify(history, weak, weights, full, level):
    ordinary = {a for (k, a, b), state in history if k in "SR"}
    forced = {i for i in ordinary if weights[i] == 2 and i != weak}
    proved = {
        a
        for (k, a, b), state in history
        if k == "S" and state & U and bool(state & PS) == (ORDERS[state & REV][-1] == a)
    }
    if not forced <= proved:
        return 0
    no_regular = all(k != "R" for k, a, b in full)
    if no_regular and Counter(t for t in full if t[0] in "SZ") == Counter(
        t for t, state in history if t[0] in "SZ" and state & U
    ):
        return 1
    bal, x = samples(weights, full)
    # Count forced sign changes directly on the open arcs between
    # consecutive known signs, toggling the expected sign at each pole.
    polarity = []
    cut = {i for i, (t, s) in enumerate(history) if t[0] == "Z"}
    for j, ((k, a, b), state) in enumerate(history):
        point = None
        up = bool(state & U)
        if k == "D":
            high = bool(ORDERS[state & REV][-1] & a)
            polarity.append((high == bool(state & PS), True))
            continue
        if k == "T":
            point = (5 * x - 2 * x * x - 2) / (27 * (2 * x * x + 5 * x + 2))
        if k == "S" and weights[a] == 1:
            z = bal[a]
            point = (5 * z - 2 * z * z - 2) / (27 * (2 * z * z + 15 * z + 42))
        if k == "S" and weights[a] == 2 and up and level > -Rat(1, 567):
            point = -Rat(1, 567)
        if k == "L":
            point = 0
        if k == "Z" and no_regular and not up and level < -Rat(1, 27):
            if {(j - 1) % len(history), (j + 1) % len(history)}.isdisjoint(cut):
                point = -Rat(1, 27)
        if point is not None and point != level:
            polarity.append((point > level, False))
    assert polarity
    changes = sum(
        (sign ^ pole) != nxt
        for (sign, pole), (nxt, _) in zip(polarity, polarity[1:] + polarity[:1])
    )
    return 2 if changes > sum(k == "D" for k, a, b in full) else 3


def check(i, profile):
    weights = dict(zip(LABELS, map(int, profile[:5]), strict=True))
    totals = [0] * 7
    plans = defaultdict(list)
    for full in all_allocations(profile):
        totals[0] += 1
        for key in multisets(weights, full):
            totals[1] += 1
            plans[key].append(full)
    level = Rat(-72 if i == 14 else -63, 1000)
    for (key, weak, real), allocations in plans.items():
        for hist in backward(key, weak, real, weights[1] == 0):
            totals[2] += len(allocations)
            for full in allocations:
                reason = classify(hist, weak, weights, full, level)
                if reason:
                    if reason == 3:
                        assert i == 25
                        assert classify(hist, weak, weights, full, Rat(-58, 1000)) == 2
                    totals[3] += 1
                    totals[3 + reason] += 1
    incoming.cache_clear()
    return tuple(totals)


if __name__ == "__main__":
    from csv import DictReader
    root = Path(__file__).resolve().parents[1]

    def table(name):
        with (root/name).open(encoding="ascii") as stream:
            return list(DictReader(stream, delimiter="\t"))

    data = table("data/gap186.tsv")
    boundary = [r for r in data if (r["n"], r["E"]) == ("15", "8")]
    assert len(boundary) == 26 and len(data) == 430
    print("Row profile allocations real walks strong residue level1 level2")
    totals = []
    for i in ROWS:
        p = boundary[i-1]["profile"]
        result = check(i, p)
        print(i, p, *result, flush=True)
        totals.append(result)
    print("Total", *map(sum, zip(*totals)))
    excluded = [boundary[i-1] for i in ROWS]
    retained = [r for r in data if r not in excluded]
    small = [r for r in retained if r["E"] == "8"]
    assert len(retained) == 422 and len(small) == 72
    print("Remaining E=8:", len(small), "all:", len(retained))
    assert retained == table("results/gap187.tsv")
    assert small == table("results/boundary187.tsv")
    assert [dict(x, row15=str(i)) for i,x in zip(ROWS,excluded)] == table("results/excluded187.tsv")
