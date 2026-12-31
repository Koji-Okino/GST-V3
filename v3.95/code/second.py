"""Independent integer verifier of the v3.95 certificates.

For each alleged weak comparison, put a test point in each gap in turn,
imposing the opposite strict order. Check impossibility by integer elimination
of strict linear inequalities on the four values relative to the fifth.
Recover the moment expressions by successive synthetic divisions. Remove
the seventh coefficients and discriminant corrections, then test the remaining
quadratic on an integer kernel basis and pairwise sums.
"""
import limit
from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations
import json
from math import gcd
from pathlib import Path
import sys
from typing import NamedTuple

LABELS = tuple("12345") + tuple(map("".join, combinations("12345", 2)))
ABC = "ABCDEFGHIJKLMNO"


def need(condition, message):
    if not condition:
        raise ValueError(message)


def integers(values):
    return all(type(x) is int for x in values)


@lru_cache(None)
def relabellings(profile):
    maps = []
    for p in permutations("12345"):
        renaming = dict(zip("12345", p))
        image = ["".join(sorted(renaming[v] for v in e)) for e in LABELS]
        indices = [LABELS.index(v) for v in image]
        if all(profile[i] == profile[j] for i, j in enumerate(indices)):
            maps.append([ABC[j] for j in indices])
    return maps


def images(profile, word):
    """Lift the signed word to its doubled period and start at every positive A."""
    answer = set()
    n = len(word)
    for table in relabellings(profile):
        s = "".join(table[ABC.index(c.upper())] for c in word)
        s = "".join(a if b.isupper() else a.lower() for a, b in zip(s, word))
        period = s + s.swapcase()
        for start, ch in enumerate(period):
            if ch == "A":
                for step in (1, -1):
                    answer.add("".join(period[(start+step*j) % (2*n)] for j in range(n)))
    return answer


def kernel(columns):
    """A spanning set over Q for the kernel, represented by integer vectors."""
    d = len(columns)
    basis = [[int(i == j) for j in range(d)] for i in range(d)]
    for row in zip(*columns):
        values = [sum(a*b for a, b in zip(row, v)) for v in basis]
        if not any(values):
            continue
        pos = next(i for i, x in enumerate(values) if x)
        pivot, anchor = values.pop(pos), basis.pop(pos)
        for i, c in enumerate(values):
            if c:
                r = [pivot*x - c*y for x, y in zip(basis[i], anchor)]
                scale = gcd(*r)
                need(scale > 0, "basis dependence")
                basis[i] = [z // scale for z in r]
    return basis


class Contrast(NamedTuple):
    b: tuple
    a: int
    marks: list     # finite invisible positions
    hidden: list    # split labels with an extra pair
    roots: list     # (left endpoint, right endpoint, variable index)
    sign: int       # sign at the last visible sample after monic division
    points: list    # visible samples (including the pole if visible)
    mode: str
    weights: list


def impossible(inequalities):
    """Fourier-Motzkin elimination. Each row has strictly positive dot product."""
    rows = set(inequalities)
    for _ in range(4):
        if not rows:
            return False
        if any(not any(r) for r in rows):
            return True

        def cost(j):
            return sum(r[j] > 0 for r in rows)*sum(r[j] < 0 for r in rows)
        k = min(range(len(next(iter(rows)))), key=cost)
        lower, upper, fresh = [], [], set()
        for row in rows:
            rest = row[:k]+row[k+1:]
            if row[k]:
                (lower if row[k] > 0 else upper).append((abs(row[k]), rest))
            else:
                fresh.add(rest)
        for a, u in lower:
            for b, v in upper:
                r = tuple(b*x+a*y for x, y in zip(u, v))
                scale = gcd(*r)
                if not scale:  # impossible strict inequality 0 > 0
                    return True
                fresh.add(tuple(x//scale for x in r))
        rows = fresh
    return bool(rows)


def test_weak(n, records, weak):
    """Show x_i <= x_j. A contrary x_j < t < x_i admits a generic t."""
    bounds = {k: (k, k) for k in range(1, n)}
    for record in records:
        if record.mode != 'extra':
            for l, r, k in record.roots:
                bounds[k] = (l, r)
    for i, j in weak:
        need(integers((i, j)) and i != j and i in bounds and j in bounds, "comparison")
        # g marks lie to the left of t. Then lower(j) <= g < upper(i).
        for g in range(bounds[j][0], bounds[i][1]):
            rows = []
            for c in records:
                if c.mode == 'extra':
                    continue
                if c.mode == 'outside' and not c.points[0] <= g < c.points[-1]:
                    continue  # unknown sign of the remaining affine factor
                # Count removed real factors to the right. Extra pairs
                # contribute an even number away from the finite root set.
                right = sum(k > g for k in c.marks)
                for l, r, k in c.roots:
                    if g < l or k == i:
                        right += 1
                    elif g < r and k != j:
                        break  # root could lie on either side; omit inequality
                else:
                    sign = -c.sign if right % 2 else c.sign
                    rows.append(tuple(sign*x for x in c.b[:4]))
            need(impossible(rows), ("unproved comparison", i, j, g))


def verify(profile, word, pole, V, X, weak, products, weights, squares):
    n = len(word)
    need(type(pole) is int and 0 <= pole < n, "pole")
    need(len(profile) == 15 and set(profile) <= set("012"), "multiplicities")
    need(sum(map(int, profile)) == 19 and word.startswith("A"), "profile or initial mark")
    need(all(c in ABC + ABC.lower() for c in word), "split name")
    types = [ABC.index(c.upper()) for c in word]
    deficits = [int(m)-types.count(i) for i, m in enumerate(profile)]
    need(set(deficits) <= {0, 2} and not deficits[types[pole]], "missing pair or nonsimple pole")
    need(integers(weights), "weights")
    missing = [i for i, u in enumerate(deficits) if u]
    # Certificate indices: 1..n-1 finite marks, then pair traces, four
    # coefficient differences and the individual retained residual roots.
    first_root = n+len(missing)+4
    end = first_root
    cursor = 0
    seventh = [0]*5
    disc = Counter()
    records = []
    strict = n-2
    has_strict = False
    for number, b in enumerate(V+X):
        need(len(b) == 5 and integers(b) and sum(b) == 0 and any(b), "contrast")
        f = list(b)+[i+j for i, j in combinations(b, 2)]
        a = f[types[pole]]
        degree = 9 - sum(int(m) for m, val in zip(profile, f) if val == 0)
        forced = sorted((i-pole) % n for i, u in enumerate(types) if i != pole and not f[u])
        hidden = [i for i in missing if f[i] == 0]
        samples = []
        for i, u in enumerate(types):
            if i == pole or not f[u]:
                continue
            rank = (i-pole) % n
            neg = (f[u] < 0) ^ word[i].islower() ^ word[pole].islower() ^ (i > pole)
            # Divide the value by the sign of the removed monic product.
            neg ^= bool(sum(h > rank for h in forced) % 2)
            samples.append((rank, neg))
        if a:
            samples.extend(((0, (a < 0) ^ bool(degree % 2)), (n, a < 0)))
        need(samples, "no visible sign")
        samples.sort()
        pts = [i for i, _ in samples]
        windows = [(i, j) for (i, s), (j, t) in zip(samples, samples[1:]) if s != t]
        sign = -1 if samples[-1][1] else 1
        if number >= len(V):
            need(a and degree == 2 and not windows, "extra quadratic")
            mode, count = 'extra', len(pts)-2
        elif not a and degree == len(windows)+1:
            mode, count = 'outside', 2
        else:
            need(degree == len(windows), "saturation")
            mode, count = ('visible' if a else 'invisible'), 1
        need(cursor+count <= len(weights), "short weight list")
        wt = weights[cursor:cursor+count]
        cursor += count
        if mode in ('outside', 'extra'):
            need(all(w >= 0 for w in wt), "negative inequality multiplier")
            has_strict |= any(wt)
        roots = [(l, r, end+k) for k, (l, r) in enumerate(windows)]
        end += len(roots)
        strict += sum(int(i > 0)+int(j < n) for i, j in windows)
        strict += int(mode == 'invisible')
        records.append(Contrast(tuple(b), a, forced, hidden, roots, sign, pts, mode, wt))
        scale = {'visible': 4*a, 'extra': 4*a, 'invisible': -1, 'outside': sign}[mode]
        for j in range(5):
            seventh[j] += scale*sum(wt)*b[j]
        for i in hidden:
            disc[i] += sum(wt)*a*a
    need(not any(seventh), "seventh coefficients")
    need(all(x >= 0 for x in disc.values()), "missing pair sign")
    need(cursor+len(squares) == len(weights), "weight list length")
    for square, m in zip(squares, weights[cursor:]):
        need(square and m >= 0 and len({i for i, _ in square}) == len(square), "square")
        for i, c in square:
            need(integers([i, c]) and 2 <= i < end, "square indices")
    test_weak(n, records, weak)
    for i, j, mult in products:
        need(integers([i, j, mult]) and 0 <= i <= j < strict+len(weak) and mult > 0,
             "product or multiplier")
        has_strict |= j < strict
    need(has_strict, "no strict term")

    def evaluate(v, first_only=False):
        # Independent coordinates: sigma_1 = 0, then consecutive finite
        # gaps, hidden midpoints and retained roots. Convert square indices
        # back to the certificate coordinates where sigma_5 = 0.
        sig = [0]+v[:4]
        positive = v[4:4+n-2]
        t = [None, 0]
        for gap in positive:
            t.append(t[-1]+gap)
        midpoint = dict(zip(missing, v[n+2:first_root-2]))
        t.extend(2*midpoint[i] for i in missing)
        t.extend(s-sig[4] for s in sig[:4])
        t.extend(v[first_root-2:])
        need(len(t) == end, "coordinate count")
        linear, q = [], 0
        for c in records:
            a, wt = c.a, c.weights
            # Synthetic division of the three highest coefficients. The
            # contribution of tau and those of discriminants are checked
            # separately. Replace each hidden pair by its midpoint twice.
            z, y = -sum(s*x for s, x in zip(sig, c.b)), 0
            roots = [t[i] for i in c.marks]
            for i in c.hidden:
                roots.extend([midpoint[i]]*2)
            for l, r, k in c.roots:
                roots.append(t[k])
                if l:
                    positive.append(t[k]-t[l])
                if r < n:
                    positive.append(t[r]-t[k])
            for x in roots:
                z += a*x
                y += z*x
            if c.mode == 'visible':
                linear.append(z)
                q += 4*a*wt[0]*y
            elif c.mode == 'invisible':
                positive.append(c.sign*z)
                q -= wt[0]*y
            elif c.mode == 'outside':
                q += c.sign*sum(m*(z*t[i]+y) for i, m in zip((c.points[-1], c.points[0]), wt))
            else:
                q += 4*a*sum(m*((a*t[i]+z)*t[i]+y) for i, m in zip(c.points[1:-1], wt))
        if first_only:
            return linear
        need(not any(linear) and len(positive) == strict, "kernel or strict indexing")
        positive.extend(t[j]-t[i] for i, j in weak)
        q += sum(m*positive[i]*positive[j] for i, j, m in products)
        q += sum(m*sum(c*t[i] for i, c in sq)**2 for m, sq in zip(weights[cursor:], squares))
        need(q == 0, "nonzero quadratic on kernel")

    columns = []
    size = end-2
    for i in range(size):
        v = [0]*size
        v[i] = 1
        columns.append(evaluate(v, True))
    basis = kernel(columns)
    for v in basis:
        evaluate(v)
    for u, v in combinations(basis, 2):
        evaluate([i+j for i, j in zip(u, v)])
    return Counter(products=len(products), comparisons=len(weak), contrasts=len(V),
                   extras=len(X), squares=len(squares), corrections=int(any(disc.values())))


def verify_all(rows, records):
    assigned = {}
    stats = Counter()
    for line, p, w, targets, pole, *tail in records:
        need(type(line) is int and 1 <= line <= len(rows) and tuple(rows[line-1]) == (p, w),
             "representative")
        orbit = images(p, w)
        expected = [k for k, (q, z) in enumerate(rows, 1) if q == p and z in orbit]
        need(integers(targets) and line in targets and targets == expected, "signed orbit")
        need(all(i not in assigned for i in targets), "overlap")
        stats.update(verify(p, w, pole, *tail))
        assigned.update(dict.fromkeys(targets, line))
    return assigned, stats


if __name__ == "__main__":
    rows = [line.split() for line in Path(sys.argv[1]).read_text(encoding="ascii").splitlines()]
    records = [json.loads(s) for s in Path(sys.argv[2]).read_text(encoding="ascii").splitlines()]
    covered, stats = verify_all(rows, records)
    print(len(records), "certificates cover", len(covered), "orders.", dict(stats))
    print("Representatives:", sorted(set(covered.values())))
    print("Covered:", sorted(covered))
