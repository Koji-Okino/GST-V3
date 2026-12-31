"""Recompute (50) from the local rules of [1, Section 3].

This enumeration is specific to the triangle profile of Theorem 3. It
starts at S3, as 3 cannot be distinguished. No data or enumeration code
is imported. The rules for local events are inherited from v3.183.
"""
from collections import Counter
from functools import cache
from itertools import combinations, permutations, product
from pathlib import Path
from runpy import run_path

run_path(str(Path(__file__).resolve().with_name("limit.py")))
labels = "12345"
pairs = ["".join(e) for e in combinations(labels, 2)]
weights = dict(zip(list(labels) + pairs, map(int, "111122332332423"), strict=True))
residual = {
    e: 15 - sum(n for s, n in weights.items() if len(set(s) & set(e)) != 1)
    for e in pairs
}
edges = sorted(e for e in pairs if residual[e])
assert [e for e in edges for _ in range(residual[e])] == "14 24 34 35 35 45".split()


def skeletons():
    # A collision L or U uses 35 with 14 or 24. Only 35 can be doubled.
    # Every triangle is 345. Labels 1 and 2 have degree one, so no J
    # is possible. One triangle exhausts edge 34.
    for h, first, second in product(
        ["", "T345", "F1345", "F2345"],
        ["", "L1435", "U3514"], ["", "L2435", "U3524"]
    ):
        selected = [v for v in (h, first, second) if v]
        need = Counter()
        if h:
            need.update(["34", "35", "45"])
        for y in (first, second):
            if y:
                need.update([y[1:3], y[3:]])
                if y[0] == "U":
                    need.update([y[1:3]])
        left = [residual[e] - need[e] for e in edges]
        if min(left) < 0:
            continue
        single = {0: [""], 1: ["D", "Y"], 2: ["DD", "DY", "YY", "X"]}
        for xyz in product(*(single[k] for k in left)):
            yield selected + [a + e for e, events in zip(edges, xyz) for a in events]


def allocations():
    # Use (45), (47), (48) of [1]. A W can occur only at label 5.
    for base in skeletons():
        n = Counter(x[0] for x in base)
        d = n["D"]
        room = d - n["U"] - n["F"]
        if room < 0 or d < max(1, n["L"], n["X"], n["Y"]):
            continue
        remaining = weights.copy()
        for t in base:
            if t[0] in "DXY":
                remaining[t[1:]] -= 1 + int(t[0] == "Y")
            if t[0] == "F":
                remaining[t[1]] -= 1
        if min(remaining.values()) < 0:
            continue
        credit = 1 + sum(n[c] for c in "TLUF") - n["Y"]
        choices = [e for e in pairs for _ in range(remaining[e] // 2)]
        options = [[""], ["S", "R"], ["SS", "RS", "RR"] + ["W"] * int(room > 0)]
        for c in range(min(d, credit) + 1):
            for marked in sorted(set(combinations(choices, c))):
                group = base + ["C" + x for x in marked]
                group += ["B" + e for e in pairs
                          for _ in range(remaining[e] - 2 * marked.count(e))]
                for sw in product(*(options[remaining[i]] for i in labels)):
                    z = credit - c - "".join(sw).count("R")
                    if z >= 0:
                        sing = [m + i for i, kind in zip(labels, sw) for m in kind]
                        yield tuple(sorted(group + ["Z"] * z + sing))


def real_parts(full):
    if "R3" in full or "R4" in full or full.count("R5") == 2:
        return
    count = Counter(full)
    weak = ["1", "2"] if "T345" in count else [""]
    for t in full:
        if t.startswith("F"):
            weak = [t[1]]
    # Consider every removal of conjugate pairs. Discard a pattern early
    # only if its mandatory positive poles exceed all possible S,T,Z.
    fixed = sum(x[0] in "BCDXYLU" for x in count if count[x] % 2)
    if fixed > sum(t[0] in "STZ" for t in full):
        return
    groups = [tuple((x,) * k for k in range(count[x], -1, -2)) for x in count]
    for w in weak:
        fixed_s = "1234".replace(w, "")
        if any("S" + i not in count for i in fixed_s):
            continue
        for selected in product(*groups):
            real = sum(selected, ())
            a = sum(x[0] in "BCDXYLU" for x in real)
            b = sum(x[0] in "STZ" for x in real)
            if a <= b and 2 * len(fixed_s) <= a + b:
                yield w, real


@cache
def move(w, t, order, up, psi):
    # Each interval [i,j] in flips reverses a consecutive block.
    k = t[0]
    lo, hi = order[0], order[-1]
    if k in "BCDXYLU":
        if up != -1:
            return
        low, high = "".join(sorted(order[:2])), "".join(sorted(order[-2:]))
        e = t[1:3]
        if e not in (low, high):
            return
        if k in "LU":
            if t[3:] not in (low, high):
                return
            flips = [[0, 1], [3, 4]]
            if k == "U":
                flips.pop(int(e == high))
        else:
            i, j = {"B": (1, 1), "C": (2, 2), "D": (2, 1),
                    "X": (3, 1), "Y": (3, 2)}[k]
            pair, tri = ([0, 1], [2, 4]) if e == low else ([3, 4], [0, 2])
            flips = [pair] * (i % 2) + [tri] * (j % 2)
    elif k in "SRWF":
        i = t[1]
        if i not in (lo, hi):
            return
        epsilon = 1 if i == hi else -1
        if k == "S" and i not in ("5", w) and (up, psi) != (1, epsilon):
            return
        if (k == "R" or (k == "S" and up < 0)) and psi != -epsilon:
            return
        if k in "WF" and psi != epsilon * up:
            return
        other = [1, 4] if i == lo else [0, 3]
        flips = [] if k == "W" else [other]
        if k == "F":
            outsider = "2" if i == "1" else "1"
            j = order.index(outsider)
            if j not in other:
                return
            # The two reversals leave the triple in its original order.
            start = other[0] + int(j == other[0])
            flips.insert(0, [start, start + 2])
    elif k == "T":
        rank = sorted(order.index(i) for i in "345")
        if up == 1:
            if rank != [1, 2, 3]:
                return
        elif not ((rank == [0, 1, 2] and hi == w) or (rank == [2, 3, 4] and lo == w)):
            return
        flips = [[rank[0], rank[-1]]]
    else:
        assert k == "Z"
        flips = []
    for i, j in flips:
        order = order[:i] + order[i:j+1][::-1] + order[j+1:]
    return order, up if k in "RWF" else -up, -psi if k in "SRBXYUT" else psi


def walks(w, real):
    # At the S3 anchor, 3 is least, incoming u positive, Psi negative.
    remaining = list(real)
    remaining.remove("S3")
    tokens = tuple(sorted(set(remaining)))
    counts = [remaining.count(t) for t in tokens]
    length = len(real)

    @cache
    def branch(state):
        return [(i, r, (tokens[i], *state), int(state[1] < 0 and tokens[i][0] in "SZT"))
                for i, t in enumerate(tokens) if (r := move(w, t, *state))]

    # After S3 the sign of u starts negative and must end positive.
    # Alternation determines the required number of further positive
    # incoming signs among flips. Only S,T,Z may fill those positions.
    flips = sum(x[0] not in "WRF" for x in remaining)
    assert flips % 2 == 1
    spare = sum(x[0] in "SZT" for x in remaining) - flips // 2

    def step(history, state, end, room):
        if len(history) == length:
            if state == end:
                assert room == 0
                yield history
            return
        for i, after, entry, cost in branch(state):
            if counts[i] and cost <= room:
                counts[i] -= 1
                yield from step(history + [entry], after, end, room - cost)
                counts[i] += 1

    for p in permutations("1245"):
        s = "3" + "".join(p)
        yield from step([("S3", s, 1, -1)], (s[0] + s[:0:-1], -1, 1), (s[::-1], 1, 1), spare)
    branch.cache_clear()


def census():
    seen = set()
    groups = {}
    for full in allocations():
        assert full not in seen
        seen.add(full)
        for key in real_parts(full):
            groups.setdefault(key, []).append(full)
    totals = len(seen), sum(map(len, groups.values())), len(groups)
    print("Allocations, real multisets, groups", *totals)
    assert totals == (4169, 1287, 1285)
    total = strong = fails = 0
    survivors = Counter()
    signed = Counter()
    for (w, real), options in groups.items():
        for path in walks(w, real):
            total += len(options)
            # The only degree-two label is 5. Test [1, after (49)].
            if {"S5", "R5"}.intersection(real) and not any(
                t == "S5" and u == 1 and ((o[-1] == "5") == (psi == 1))
                for t, o, u, psi in path
            ):
                continue
            strong += len(options)
            for full in options:
                # Reciprocal obstruction [1, (46)].
                if (not any(t[0] == "R" for t in full)
                    and sorted(t for t in full if t[0] in "SZ")
                    == sorted(t for t, o, u, psi in path if t[0] in "SZ" and u > 0)):
                    fails += 1
                    continue
                skeleton = tuple(t for t in full if t[0] in "DXYLUTF")
                survivors[w, skeleton] += 1
                signed[w, tuple(path), full] += 1
    totals = total, strong, fails, sum(survivors.values())
    print("Traversals, passes, reciprocal failures, remaining", *totals)
    assert totals == (53008, 50468, 34468, 16000)
    expected = {}
    for w, v in ("12", "21"):
        expected[w, ("D14", "D24", "D35", "T345")] = 262
        for i, j, nt, nf in ((w, v, 4524, 40), (v, w, 3166, 8)):
            d, two = "D" + i + "4", "L" + j + "435"
            expected[w, (d, two, "T345")] = nt
            expected[w, (d, "F" + w + "345", two)] = nf
    assert dict(survivors) == expected
    for (w, skeleton), value in sorted(survivors.items()):
        print(w, *skeleton, value)
    from hashlib import sha256
    assert signed.total() == 16000
    print("S3 multiset", sha256(repr(sorted(signed.items())).encode("ascii")).hexdigest())
    print("Equation (50) verified at S3. First family 524, second family 15476.")


if __name__ == "__main__":
    census()
