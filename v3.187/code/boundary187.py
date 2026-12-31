"""Forward order and sign test at (n,g,E)=(15,6,8).

Extends real183.py of GST v3.183, Section 3 (DOI 10.5281/zenodo.25741498).
The eight selected graphs carry at most one triangle with multiplicity.
No inequality on the number of D marks is assumed.
"""

import argparse
from hashlib import sha256
from pathlib import Path
from runpy import run_path

run_path(str(Path(__file__).resolve().with_name("limit.py")))
from collections import Counter, defaultdict
from fractions import Fraction as F
from itertools import combinations, permutations, product
from functools import lru_cache, cache

V = "12345"
P = ["".join(i) for i in combinations(V, 2)]
T = list(V) + P
TARGETS = {
     7: "011122343232333",
     8: "011122343232423",
    11: "011123342332323",
    14: "011123443222233",
    15: "011123443222323",
    20: "111111233233443",
    21: "111111234234333",
    25: "111112224233334",
}
DIGEST = "8526ea28bf6daf4afd72e5f5a0626e515e562ee1b8d9588b34506dd27d74cfce"


def allocations(n, profile):
    w = dict(zip(T, map(int, profile), strict=True))
    assert sum(w.values()) == 33 and max(w[i] for i in V) <= 2
    e = {ij: n - sum(w[s] for s in T if len(set(s) & set(ij)) != 1) for ij in P}
    assert min(e.values()) >= 0 and sum(e.values()) == 8
    edges = [s for s in P if e[s]]

    packets = {}
    for s in edges:
        for t, k in [("D", 1), ("X", 2), ("Y", 1)]:
            packets[t + s] = Counter([s] * k)
    for a, b in combinations(edges, 2):
        if set(a).isdisjoint(b):
            packets["L" + a + b] = Counter([a, b])
            for i, j in ((a, b), (b, a)):
                packets["U" + i + j] = Counter([i, i, j])
    # Tijk is an unmarked triple. Fhijk is an exceptional singleton
    # isolating h with close triple ijk. Its order is one for F, two for J.
    for a, b, c in combinations(edges, 3):
        if len(set(a + b + c)) != 3:
            continue
        tri = "".join(sorted(set(a + b + c)))
        packets["T" + tri] = Counter([a, b, c])
        for i in sorted(set(V) - set(tri)):
            if not w[i]:
                continue
            if w[i] == 2:
                packets["J" + i + tri] = Counter([a, b, c])
            packets["F" + i + tri] = Counter([a, b, c])

    def partition(left, start, q):
        if not left:
            yield q
            return
        for i, (t, need) in enumerate(packets.items()):
            if i >= start and need <= left:
                yield from partition(left - need, i, q + Counter([t]))

    def ordinary(keys, capacity, budget, q):
        if not keys:
            if budget >= 0:
                yield q + Counter({"Z": budget})
            return
        s, *tail = keys
        if len(s) == 2:
            for c in range(min(budget, capacity[s] // 2) + 1):
                extra = Counter({"C" + s: c, "B" + s: capacity[s] - 2 * c})
                yield from ordinary(tail, capacity, budget - c, q + extra)
        else:
            for r in range(min(budget, capacity[s]) + 1):
                for word in {0: [""], 1: ["S"], 2: ["SS", "W"]}[capacity[s] - r]:
                    extra = Counter(t + s for t in word + "R" * r)
                    yield from ordinary(tail, capacity, budget - r, q + extra)

    for base in partition(+Counter(e), 0, Counter()):
        rem = w.copy()
        counts = Counter(t[0] for t in base.elements())
        assert sum(counts[c] for c in "TFJ") <= 1
        if w["1"] == 0 and not any(t[0] == "T" and "1" not in t for t in base.elements()):
            continue
        for t in base.elements():
            if t[0] in "DXY":
                rem[t[1:]] -= 2 if t[0] == "Y" else 1
            if t[0] in "FJ":
                if t[0] == "J":
                    rem[t[1]] -= 1
                rem[t[1]] -= 1
        if min(rem.values()) < 0:
            continue
        budget = (
            n // 3
            - 4
            + counts["T"]
            + counts["F"]
            + counts["J"]
            + counts["L"]
            + counts["U"]
            - counts["Y"]
        )
        yield from ordinary(T, rem, budget, base)


def real_parts(q):
    # Conjugates have identical labels and type. Positive simple poles
    # require at least one intervening sign change.
    pos = sorted(t for t in q if t[0] in "BCYDXLU")
    other = sorted(t for t in q if t not in pos)
    required = sum(q[t] % 2 for t in pos)
    for counts in product(*(range(q[t] % 2, q[t] + 1, 2) for t in other)):
        potential = sum(c for c, t in zip(counts, other) if t[0] in "SZTJ")
        if potential < required:
            continue
        extra = [t for t, c in zip(other, counts) for _ in range(c)]

        def fill(i, slack, word):
            if i == len(pos):
                yield tuple(sorted(word))
                return
            t = pos[i]
            for x in range(0, min(slack, q[t]) + 1, 2):
                yield from fill(i + 1, slack - x, word + [t] * (x + q[t] % 2))

        yield from fill(0, potential - required, extra)


@lru_cache(None)
def advance(order, sign, symbol):
    t, s = symbol[0], symbol[1:]

    def named(block):
        return "".join(sorted(block))

    if t == "Z":
        return order, -sign
    if t in "SRW":
        if s != order[0] and s != order[-1]:
            return
        if t == "W":
            return order, sign
        after = s + order[:0:-1] if s == order[0] else order[-2::-1] + s
        return after, sign if t == "R" else -sign
    if sign != -1:
        return
    a, b = order[:2], order[-2:]
    if t in "LU":
        if {named(a), named(b)} != {s[:2], s[2:]}:
            return
        if t == "L" or named(a) != s[:2]:
            a = a[::-1]
        if t == "L" or named(b) != s[:2]:
            b = b[::-1]
        return a + order[2] + b, 1
    if s == named(a):
        pair, triple = a, order[2:]
    elif s == named(b):
        pair, triple = b, order[:3]
    else:
        return
    if t in "BXY":
        pair = pair[::-1]
    if t in "BDX":
        triple = triple[::-1]
    return (pair + triple if s == named(a) else triple + pair), 1


def allocs(p, all_allocations):
    known = "".join(i for i, a in zip(V, p) if a == "1")
    missing = "".join(i for i, a in zip(V, p) if a == "0")
    for q in all_allocations:
        tri = [t for t in q.elements() if t[0] == "T"]
        exc = [t for t in q.elements() if t[0] in "FJ"]
        assert len(tri) + len(exc) <= 1
        if missing:
            assert tri and missing not in tri[0]
        if tri:
            out = missing or sorted(set(V) - set(tri[0]))
        elif exc:
            out = exc[0][1]
        else:
            out = [""]
        for weak in out:
            uniq = "".join(i for i in known if i != weak)
            assert uniq
            if any(q["R" + i] for i in uniq):
                continue
            if any(q["R" + i] > 1 and i != weak for i in V):
                continue
            for w in real_parts(q):
                # If R=0 and every available sign change is needed,
                # all S and zeros must be real with positive incoming sign.
                if not any(t[0] == "R" for t in q) and (
                    sum(t[0] in "BCYDXLU" for t in w)
                    == sum(t[0] in "SZTJ" for t in q.elements())
                ):
                    continue
                if sum(t[0] in "BCYDXLUSZTJ" for t in w) < 2 * len(uniq):
                    continue
                yield (uniq, weak, w), q


@cache
def step(o, u, psi, t, unique, weak):
    c = t[0]
    eps = -1 if t[1:2] == o[0] else 1
    if c == "T":
        tri = set(t[1:])
        if u == 1:
            if set(o[1:4]) != tri:
                return
            return o[0] + o[1:4][::-1] + o[-1], -u, -psi
        if tri == set(o[:3]) and weak == o[-1]:
            return o[:3][::-1] + o[3:], -u, -psi
        if tri == set(o[2:]) and weak == o[0]:
            return o[:2] + o[2:][::-1], -u, -psi
        return
    if c in "FJ":
        if t[1] not in (o[0], o[-1]) or psi != eps * u:
            return
        z = o[1:] if eps == -1 else o[:-1]
        out = (set(V) - set(t[1:])).pop()
        if out not in (z[0], z[-1]):
            return
        if c == "F":
            z = z[1:] + out if out == z[0] else out + z[:3]
        else:
            z = out + z[:0:-1] if out == z[0] else z[-2::-1] + out
        return (
            (t[1] + z if eps == -1 else z + t[1]),
            u if c == "F" else -u,
            psi if c == "F" else -psi,
        )
    v = advance(o, u, t)
    if not v:
        return
    if c == "W" and psi != eps * u:
        return
    if c == "S" and t[1] in unique and (u != 1 or psi != eps):
        return
    if c == "S" and u == -1 and psi == eps:
        return
    if c == "R" and psi == eps:
        return
    return *v, (-psi if c in "SRBXYU" else psi)


def paths(uniq, weak, w, missing):
    anchor = "S" + uniq[0]
    pending = Counter(w)
    pending[anchor] -= 1
    pos = "BCYDXLU"
    flexible = "SZTJ"
    spare = (sum(t[0] in flexible for t in w) - sum(t[0] in pos for t in w)) // 2

    @cache
    def moves(o, u, psi, tight):
        seq = []
        for t in pending:
            if u == -1 and tight and t[0] in flexible:
                continue
            if missing and t[0] == "T" and (u != 1 or psi != (-1 if o[0] == "1" else 1)):
                continue
            v = step(o, u, psi, t, uniq, weak)
            if v:
                seq.append((t, v, int(u == -1 and t[0] in flexible)))
        return seq

    def visit(o, u, psi, hist, goal, z):
        if len(hist) == len(w):
            if o == goal and (u, psi) == (1, 1):
                yield hist
            return
        for t, v, cost in moves(o, u, psi, z == 0):
            if pending[t] == 0:
                continue
            pending[t] -= 1
            yield from visit(*v, hist + [(t, o, u, psi)], goal, z - cost)
            pending[t] += 1

    for p in permutations(V.replace(uniq[0], "")):
        order = uniq[0] + "".join(p)
        first = advance(order, 1, anchor)
        yield from visit(*first, 1, [(anchor, order, 1, -1)], order[::-1], spare)
    moves.cache_clear()


def filter1(hist, weak, p):
    for i, a in zip(V, p):
        if a != "2" or i == weak:
            continue
        both = False
        good = False
        for t, o, u, v in hist:
            if t in ("S" + i, "R" + i):
                both = True
                eps = 1 if i == o[-1] else -1
                if t[0] == "S" and u == 1 and v == eps:
                    good = True
        if both and not good:
            return False
    return True


# Subtract the non-singleton excesses in the label identity.
# We evaluate only when there is no exceptional singleton. At T the
# missing label fixes x, whose reciprocal enters the other outsider.
def s(p):
    return F(-(p - 2) * (2 * p - 1), 27 * (2 * p * p + 15 * p + 42))


def v(p):
    return F(-(p - 2) * (2 * p - 1), 27 * (2 * p + 1) * (p + 2))


def labels(p, q):
    total = {i: F(-18 + 2 * int(a)) for i, a in zip(V, p)}
    tri = None
    for t in q.elements():
        c = t[0]
        assert c not in "FJ"
        if c == "T":
            tri = t[1:]
        for i in V:
            if c in "DXY" and i in t:
                total[i] -= 1 + int(c == "X")
            if c in "LU":
                if i in t:
                    total[i] -= 1 + int(c == "U" and i in t[1:3])
                else:
                    total[i] += F(1, 2) if c == "L" else F(2, 3)
            if c == "T" and i in t:
                total[i] -= 1
    x = None
    if tri:
        assert p[0] == "0" and "1" not in tri
        x = total["1"] + 1
        assert x < -2
        (second,) = set(V) - set(tri) - {"1"}
        total[second] += 1 - 1 / x
    return {i: s(total[i]) for i, a in zip(V, p) if a == "1"}, x


def reciprocal(h, q):
    # Every simple ordinary singleton and every zero is real with
    # positive incoming u. In particular consecutive copies of Z
    # representing a multiple zero cannot pass this test.
    return not any(t[0] == "R" for t in q) and sum(
        t[0] in "SZ" for t in q.elements()
    ) == sum(t[0] in "SZ" and u == 1 for t, o, u, b in h)


def variation(h, q, p, y):
    known, x = labels(p, q)
    tape = []
    sign = 1
    noR = not any(t[0] == "R" for t in q)
    for j, (t, o, u, psi) in enumerate(h):
        c = t[0]
        if c == "D":
            eps = -1 if set(t[1:]) == set(o[:2]) else 1
            tape.append(sign * psi * eps)
            sign = -sign
            continue
        if c == "T":
            value = v(x)
        elif c == "L":
            value = 0
        elif c == "S" and t[1] in known:
            value = known[t[1]]
        elif c == "S" and u == 1 and y > s(0):
            value = s(0)  # upper bound
        elif (
            c == "Z"
            and noR
            and u == -1
            and y < -F(1, 27)
            and h[j - 1][0] != "Z"
            and h[(j + 1) % len(h)][0] != "Z"
        ):
            value = -F(1, 27)  # lower bound at a simple increasing zero
        else:
            continue
        if value != y:
            tape.append(sign * (1 if value > y else -1))
    d = sum(t[0] == "D" for t in q.elements())
    assert tape
    return sum(a != b for a, b in zip(tape, tape[1:] + [sign * tape[0]])) - d


def verify(index, p):
    plans = defaultdict(list)
    a = 0
    for q in allocations(15, p):
        a += 1
        for key, qq in allocs(p, [q]):
            plans[key].append(qq)
    walk = strong = residue = first = second = 0
    y = F(-72 if index == 14 else -63, 1000)
    for key, options in plans.items():
        for h in paths(*key, p[0] == "0"):
            walk += len(options)
            if not filter1(h, key[1], p):
                continue
            for q in options:
                strong += 1
                if reciprocal(h, q):
                    residue += 1
                elif variation(h, q, p, y) > 0:
                    first += 1
                else:
                    assert index == 25 and variation(h, q, p, F(-58, 1000)) > 0
                    second += 1
    assert strong == residue + first + second
    return a, sum(map(len, plans.values())), walk, strong, residue, first, second


def main(folder):
    source = Path(__file__).resolve().parents[1]/"data"/"gap186.tsv"
    raw = source.read_bytes()
    assert sha256(raw).hexdigest() == DIGEST
    header, *rows = raw.decode("ascii").splitlines()
    assert header == "n\tA\tE\tprofile\tstatus\tedges"
    keep = [header]
    deleted = ["row15\t" + header]
    boundary = [header]
    i = 0
    counts = Counter()
    print("Row profile allocations real walks strong residue level1 level2")
    totals = []
    for row in rows:
        n, a, e, p, _, vec = row.split("\t")
        if (n, e) == ("15", "8"):
            i += 1
            if i in TARGETS:
                assert a == "5" and p == TARGETS[i]
                result = verify(i, p)
                print(i, p, *result, flush=True)
                totals.append(result)
                deleted.append(f"{i}\t{row}")
                continue
        keep.append(row)
        counts[int(n), int(e)] += 1
        if e == "8":
            boundary.append(row)
    assert i == 26 and len(rows) == 430 and len(deleted) == 9
    assert counts == {(12,8):54, (12,10):57, (12,12):80,
                      (15,8):18, (15,10):165, (15,12):48}
    print("Total", *map(sum, zip(*totals)))
    print("Remaining E=8:", len(boundary)-1, "all:", len(keep)-1)
    if folder is not None:
        folder.mkdir(parents=True, exist_ok=True)
        for name, data in (("gap187", keep), ("boundary187", boundary),
                           ("excluded187", deleted)):
            (folder/(name+".tsv")).write_bytes(("\n".join(data)+"\n").encode("ascii"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, help="regenerate the three tables here")
    main(parser.parse_args().out)
