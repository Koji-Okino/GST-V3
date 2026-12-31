"""Two level tests at the remaining profile with a residual triangle.

All values are exact. Imported real183.py and orders183.py, both from
GST v3.183, are used as libraries. Their own main programs are not run.
"""
import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent))
import real183 as f
import orders183 as b
from collections import Counter, defaultdict
from fractions import Fraction as Q
from itertools import product

PROFILE = "111122332332423"
LEVELS = Q(-67, 1000), Q(-62, 1000)
CYCLE = "D35 S5 B13 S4 Z S2 D24 T345 B23 S5 B35 S3 B45 S1 D14 Z"
TRI = sorted("D14 D24 D35 T345".split())
DUO = [sorted(["D14", "L2435", t]) for t in ("T345", "F1345", "F2345")]
DUO += [sorted(["D24", "L1435", t]) for t in ("T345", "F1345", "F2345")]


def forward(count):
    allocations = list(f.allocations(15, PROFILE))
    count["allocations"] = len(allocations)
    sets = defaultdict(list)
    for key, q in f.allocs(PROFILE, allocations):
        sets[key].append(tuple(sorted(q.elements())))
        count["multisets"] += 1
    for key, options in sets.items():
        for h in f.paths(*key, False):
            count["traversals"] += len(options)
            if not f.filter1(h, key[1], PROFILE):
                continue
            for full in options:
                count["pass"] += 1
                if f.reciprocal(h, Counter(full)):
                    count["reciprocal"] += 1
                else:
                    yield key[1], tuple(h), full


def letters(mask):
    return "".join(str(i + 1) for i in range(5) if (1 << i) & mask)


def name(event):
    k, i, j = event
    a, z = letters(i), letters(j)
    if k == "L" and a > z:
        a, z = z, a
    return k + a + z


def reverse(count):
    weights = dict(zip(b.LABELS, map(int, PROFILE[:5])))
    sets = defaultdict(list)
    for q in b.all_allocations(PROFILE):
        count["allocations"] += 1
        for key in b.multisets(weights, q):
            count["multisets"] += 1
            sets[key].append(tuple(sorted(map(name, q))))
    for key, options in sets.items():
        for hist in b.backward(*key, False):
            count["traversals"] += len(options)
            given = {i for (k, i, j), state in hist if k in "SR" and weights[i] == 2}
            strong = {i for (k, i, j), state in hist
                      if k == "S" and state & b.U and
                      bool(state & b.PS) == (i == b.ORDERS[state & b.REV][-1])}
            if not given <= strong:
                continue
            h = tuple((name(event), "".join(map(letters, b.ORDERS[state & b.REV])),
                       1 if state & b.U else -1, 1 if state & b.PS else -1)
                      for event, state in hist)
            positive = sorted(t for t, o, u, psi in h if t[0] in "SZ" and u > 0)
            for full in options:
                count["pass"] += 1
                if (not any(t[0] == "R" for t in full)
                        and [t for t in full if t[0] in "SZ"] == positive):
                    count["reciprocal"] += 1
                else:
                    yield letters(key[1]), h, full


def check_types(w, h, full):
    residual = sorted(t for t in full if t[0] in "DXYLUTFJ")
    assert residual == TRI or residual in DUO
    assert w in ("1", "2")
    assert all("S" + i in full for i in "34" + ("1" if w == "2" else "2"))
    return sum(t[0] == "D" for t in full)


def signs(w, h, full):
    # A positive mask means above both levels, a negative mask below both.
    # Mask 2 means above the first level and below the second.
    other = "2" if w == "1" else "1"
    close = any(t[0] == "T" and u > 0 and psi != (1 if o[-1] == w else -1)
                for t, o, u, psi in h)
    if close:
        if "S" + w not in full:
            return None
        for t, o, u, psi in h:
            if t == "S" + w and (u < 0 or psi != (1 if o[-1] == w else -1)):
                return None
    samples = []
    no_regular = not any(t[0] == "R" for t in full)
    for j, (t, o, u, psi) in enumerate(h):
        kind = t[0]
        if kind == "D":
            a = psi * (1 if set(t[1:]) == set(o[-2:]) else -1)
        elif kind in "LR":
            a = 1
        elif kind == "Z":
            if (not no_regular or u > 0 or h[j-1][0] == "Z"
                    or h[(j+1) % len(h)][0] == "Z"):
                continue
            a = 1
        elif kind == "T":
            if not close and u > 0:
                continue
            a = 1
        elif kind == "S":
            i = t[1]
            if i in "34":
                a = 2
            elif i == other or (close and i == w):
                a = -1
            elif u < 0 or psi != (1 if i == o[-1] else -1):
                a = 1
            else:
                continue
        else:
            continue
        samples.append((a, kind == "D"))
    return samples


def changes(samples, level):
    multiplier, seq, arcs = 1, [], []
    for a, pole in samples:
        sign = (1 - 2 * level) if a == 2 else a
        seq.append(sign * multiplier)
        arcs.append((sign, pole))
        if pole:
            multiplier *= -1
    value = sum(i != j for i, j in zip(seq, seq[1:] + [multiplier * seq[0]]))
    assert value == sum(((-i if pole else i) != j)
                        for (i, pole), (j, _) in zip(arcs, arcs[1:] + arcs[:1]))
    return value


def verify_cycle(w, h, full):
    assert [t for t in full if t[0] != "B"] == sorted(
        TRI + "S1 S2 S3 S4 S5 S5 Z Z".split())
    assert all(t in [x[0] for x in h] for t in TRI)
    assert all(u == 1 and psi == (1 if o[-1] == t[1] else -1)
               for t, o, u, psi in h if t[0] == "S")
    assert [x[0] for x in h].count("S5") == 2
    assert sorted(u for t, o, u, psi in h if t == "Z") == [-1, 1]
    assert sum(t == "S5" and (h[j-1][0] == "S5") for j, (t, *_) in enumerate(h)) == 0
    words = []
    for flip, swap in product((False, True), repeat=2):
        word = [e[0] for e in (h[::-1] if flip else h)]
        if swap:
            word = [t.translate(str.maketrans("12", "21")) for t in word]
        j = word.index("D35")
        words.append(" ".join(word[j:] + word[:j]))
    assert min(words) == CYCLE


def anchor3(h):
    """Move to S3. On a half turn, order and Psi reverse and u is unchanged."""
    def turn(part):
        return tuple((t, o[::-1], u, -psi) for t, o, u, psi in part)
    j = next(i for i, row in enumerate(h) if row[0] == "S3")
    a = h[j:] + turn(h[:j])
    if a[0][1][-1] == "3":
        a = turn(a)
    assert a[0][1][0] == "3" and a[0][2:] == (1, -1)
    return a


def main():
    assert f.s(-17) < LEVELS[0] < f.s(-18) < f.s(-19) < LEVELS[1] < Q(-1, 27)
    c, backward = Counter(), Counter()
    rows = Counter(forward(c))
    assert rows == Counter(reverse(backward)) and c == backward
    assert tuple(c[key] for key in ("allocations", "multisets", "traversals",
                                   "pass", "reciprocal")) == (4169,1287,53008,50468,34468)
    assert rows.total() == 16000
    print("Allocations, multisets, traversals, degree-two passes, reciprocal rejections")
    print(*(c[key] for key in ("allocations", "multisets", "traversals",
                              "pass", "reciprocal")))
    table = {1: [0]*5, 3: [0]*5}
    for (w, h, full), mult in rows.items():
        d = check_types(w, h, full)
        counts = table[d]
        counts[0] += mult
        samples = signs(w, h, full)
        if samples is None:
            counts[1] += mult
        elif changes(samples, 0) > d:
            counts[2] += mult
        elif changes(samples, 1) > d:
            counts[3] += mult
        else:
            counts[4] += mult
            verify_cycle(w, h, full)
    print("D cases sign lower upper left")
    for d, vals in table.items():
        print(d, *vals)
    total = list(map(sum, zip(*table.values())))
    print("Total", *total)
    assert total[-1] == 8
    from hashlib import sha256
    normalized = Counter()
    for (w, h, full), mult in rows.items():
        normalized[w, anchor3(h), full] += mult
    print("S3 multiset", sha256(repr(sorted(normalized.items())).encode("ascii")).hexdigest())
    print("Unique cycle up to rotation, reversal and interchange of 1 and 2")
    print(CYCLE)


if __name__ == "__main__":
    main()
