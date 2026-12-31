"""Reverse check of the eighteen exclusions at n=15, E=8.

Adapted from reverse187.py, GST v3.187, Section 5 (DOI 10.5281/zenodo.25757846).

Run python -B code/reverse188.py from the distribution root.  The reverse search starts from raw profiles.
Compare the output tables only after the search. The local mathematical rules are the same as in the paper.
Labels, subsets and orders are bit masks. Traversal is backwards.
"""

from pathlib import Path
from runpy import run_path

run_path(str(Path(__file__).resolve().with_name("limit.py")))
from collections import Counter, defaultdict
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
ROWS = range(1, 19)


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
        for h in LABELS:
            if h & a:
                offer("T", tri, h, internal(tri))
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
        if any(not w[i] and not any(k == "T" and b == i for k, a, b in base) for i in LABELS):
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
        assert c["T"] + c["F"] + c["J"] <= 2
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
    weak = tuple(sorted(a if k != "T" else b for k, a, b in full if k in "TFJ"))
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

    geometric = sum(t[0] in FLEX for t in full)
    if initial > geometric:
        return
    key = sum(i for i in LABELS if weights[i] == 1 and i not in weak)
    assert key
    if any(bag["R", i, 0] >= weights[i] for i in LABELS if i not in weak and weights[i]):
        return
    for selection in product(*(range(n + 1) for _, n in others)):
        word = odd + sum(((t,) * (2 * j) for (t, n), j in zip(others, selection)), ())
        free = sum(t[0] in FLEX for t in word)
        if free < initial:
            continue
        for real in add_poles(
            0, 2 * key.bit_count() - initial - free, free - initial, word
        ):
            if not any(t[0] == "R" for t in full):
                if sum(t[0] in POLES for t in real) == geometric:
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
def incoming(state, event, key, missing):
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
        weak = b
        missing = b in missing
        if up:
            return lo | hi == ALL ^ a and (not missing or ps == (hi == weak))
        if missing:
            return False
        return (weak == lo and sum(order[2:]) == a) or (weak == hi and sum(order[:3]) == a)
    assert k == "Z"
    return True


def backward(key, real, missing):
    first_label = key & -key
    anchor = ("S", first_label, 0)
    rest = Counter(real)
    assert rest.pop(anchor) == 1
    steps = tuple(rest)
    # Encode remaining multiplicities in disjoint fields.
    width = max(rest.values()).bit_length()
    unit = tuple(1 << (width * i) for i in range(len(rest)))
    packed = sum(unit[i] * rest[t] for i, t in enumerate(steps))
    field = (1 << width) - 1
    # A negative incoming sign is compulsory at all positive poles.
    # Working backwards, each sign-changing event restores the opposite sign.
    pool = sum(n for t, n in rest.items() if t[0] in POLES | FLEX)
    required = sum(n for t, n in rest.items() if t[0] in POLES)
    assert pool % 2 == 1

    @cache
    def preceding(end):
        arcs = []
        for ix, t in enumerate(steps):
            start = end ^ toggle(t)
            if (start & REV) not in ORDERS:
                continue
            if incoming(start, t, key, missing):
                arcs.append((unit[ix], start, t, t[0] in POLES, t[0] in POLES | FLEX))
        return arcs

    @cache
    def search(remaining, end, flips, need):
        if not remaining:
            return ((),)
        out = []
        for weight, start, event, fixed, changes in preceding(end):
            if not remaining & (weight * field):
                continue
            left = flips - changes
            # From just after the anchor, u starts negative.
            if need - fixed > (left + 1) // 2:
                continue
            for path in search(remaining - weight, start, left, need - fixed):
                out.append(path + ((event, start),))
        return tuple(out)

    parity = 0
    for t, n in rest.items():
        if n % 2:
            parity ^= toggle(t)
    for order, labels in ORDERS.items():
        if labels[0] != first_label:
            continue
        target = (order | U) ^ toggle(anchor)
        end = (order ^ REV) | U | PS
        # The parity of every difference and sign is fixed by the multiset.
        if end ^ parity == target:
            for route in search(packed, end, pool, required):
                assert route[0][1] == target
                yield ((anchor, order | U),) + route
    preceding.cache_clear()
    search.cache_clear()


def classify(history, weak, weights, full, row):
    ordinary = {a for (k, a, b), state in history if k in "SR"}
    forced = {i for i in ordinary if weights[i] == 2 and i not in weak}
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
    # Transport a sampled incoming sign across that event and all
    # intervening events to the following sample, including the last arc.
    for edge in EDGES:
        degree = -2 + sum(order(t, edge) for t in full)
        sign = count = initial = 0
        prior = 1
        for event, state in history:
            val = sample(event, state, edge)
            if val:
                if sign:
                    count += val != sign
                else:
                    initial = val
                sign = val
            if order(event, edge) % 2:
                if sign:
                    sign = -sign
                else:
                    prior = -prior
        assert sign
        count += sign != prior * initial
        if count > degree:
            return 2
    if row == 6:
        # The product residue identity itself is checked by boundary188.py.
        assert sorted(t for t in full if t[0] == "T") == [("T", 28, 1)] * 2
        assert not any(t[0] == "T" for t, state in history)
        assert sorted(t for t in full if t[0] in "DXYLUFJ") in (
            [("X", 10, 0)], [("D", 10, 0)] * 2
        )
        assert sorted(a for k, a, b in full if k == "S" and a != 16) == [2, 4, 8]
        return 3
    assert row == 18
    # Compare the D signs using the two known zeros between consecutive poles.
    assert all(t[0] in "BRSZTDF" for t in full)
    triangles = [a if k == "T" else b for k, a, b in full if k in "TF"]
    assert len(triangles) == 2 and all(g & 24 == 24 for g in triangles)
    for j in (8, 16):
        assert sum(k == "D" and bool(a & j) for k, a, b in full) == 1
        assert ("S", j, 0) in full
    poles = [
        (idx, bool(state & PS) == bool(a & ORDERS[state & REV][-1]))
        for idx, ((k, a, b), state) in enumerate(history) if k == "D"
    ]
    (left, ps), (right, qs) = poles
    assert sum(t[0] == "D" for t in full) == 2
    zeros = sum(t[0] == "S" and t[1] in (8, 16) for t, state in history[left + 1:right])
    # Actual pole-crossing parity would give opposite signs for even
    # zero count. Check that the conflicting parity always occurs.
    assert (ps != qs) == (zeros % 2 == 1)
    return 4


@cache
def order(t, edge):
    """Allowed pole order minus forced zero order."""
    k, a, b = t
    if k in ORD:
        x, y = ORD[k]
        if a == edge:
            return 1 - x
        if not a & edge:
            return 1 - y
        return int(x != y)
    if k in DUO:
        x, y = DUO[k]
        if a == edge:
            return 1 - x
        if b == edge:
            return 1 - y
        return int(bool(edge & ~(a | b)) or x != y)
    if k in SING:
        if a & edge:
            return SING[k] + int(bool(b))
        return int(bool(b & edge) and b & edge != edge)
    if k == "T":
        return int(edge & a != edge)
    return 0


@cache
def sample(t, state, edge):
    """Incoming signs. Zero denotes an unused sample."""
    k, a, b = t
    labels = ORDERS[state & REV]
    low, high = labels[0], labels[-1]
    i, j = (v for v in LABELS if v & edge)
    s = 1 if labels.index(i) > labels.index(j) else -1
    u = 1 if state & U else -1
    psi = 1 if state & PS else -1
    if k in POLES:
        x, y = (ORD | DUO)[k]
        lower = a if a & low else b or ALL ^ a
        upper = a if a & high else b or ALL ^ a
        if edge & lower == edge:
            return s
        if edge & upper == edge:
            return -s

        def residue(v):
            # Only comparisons matter for the negative unpaired residue.
            return x if v & a else y if (not b or v & b) else -1

        return (residue(i) < residue(j)) - (residue(i) > residue(j))
    if k in "SR":
        if not a & edge:
            return -psi * s
        if k == "S" and u < 0:
            return 0
        return 1 if a == i else -1
    if k in "WFJ":
        return s * psi * (1 if a & edge else -1)
    if k == "T":
        # The retained comparisons are constant over x > 1 or x < -1.
        # Use three times the residues at the representative x = -3u.
        if edge & a == edge:
            return -s * u * (1 if high == b else -1)
        if u < 0 and b & edge and a & edge:
            return 0

        def rho(v):
            return 3 if v & a else -9 * u - 3 if v == b else -u - 3

        return (rho(i) < rho(j)) - (rho(i) > rho(j))
    return 0


def check(i, profile):
    weights = dict(zip(LABELS, map(int, profile[:5]), strict=True))
    totals = [0] * 8
    plans = defaultdict(list)
    for full in all_allocations(profile):
        totals[0] += 1
        for key in multisets(weights, full):
            totals[1] += 1
            plans[key].append(full)
    for (key, weak, real), allocations in plans.items():
        missing = tuple(j for j in LABELS if not weights[j] and weak.count(j)==1)
        for hist in backward(key, real, missing):
            totals[2] += len(allocations)
            for full in allocations:
                reason = classify(hist, weak, weights, full, i)
                if reason:
                    totals[3] += 1
                    totals[3 + reason] += 1
    incoming.cache_clear()
    sample.cache_clear()
    return tuple(totals)


if __name__ == "__main__":
    from csv import DictReader
    root = Path(__file__).resolve().parents[1]

    def table(name):
        with (root/name).open(encoding="ascii") as stream:
            return list(DictReader(stream, delimiter="\t"))

    data = table("data/gap187.tsv")
    boundary = [r for r in data if (r["n"], r["E"]) == ("15", "8")]
    assert len(boundary) == 18 and len(data) == 422
    print("Row profile allocations real walks strong reciprocal signs product level")
    totals = []
    for i in ROWS:
        p = boundary[i-1]["profile"]
        result = check(i, p)
        print(i, p, *result, flush=True)
        totals.append(result)
    total = tuple(map(sum, zip(*totals)))
    assert total == (427974, 20345, 201450, 198978, 47650, 149432, 216, 1680)
    print("Total", *total)
    excluded = [boundary[i-1] for i in ROWS]
    retained = [r for r in data if r not in excluded]
    small = [r for r in retained if r["E"] == "8"]
    assert len(retained) == 404 and len(small) == 54
    print("Remaining E=8:", len(small), "all:", len(retained))
    assert retained == table("results/gap188.tsv")
    assert small == table("results/boundary188.tsv")
    assert [dict(x, row15=str(i)) for i,x in zip(ROWS,excluded)] == table("results/excluded188.tsv")
