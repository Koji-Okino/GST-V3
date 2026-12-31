"""An integer check of the moment certificates, independent of the search.

Use adjacent finite gaps, midpoints of missing pairs, and the gauge sigma_1=0.
Signs are read by counting the invisible finite marks to the right. At an
invisible pole the bounded intervals consume the full degree or all but
one. The latter leaves a linear factor of constant sign on the sampled hull.
Intersect the homogeneous hyperplanes with a basis by integer column operations.
Check the remaining quadratic by evaluation on that basis and on pairwise sums.
This uses polarization, without expanding a polynomial in free variables.
"""
import limit
from collections import Counter
from functools import lru_cache
from itertools import combinations, permutations
import json
from math import gcd
from pathlib import Path
import sys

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


def check(profile, word, pole, contrasts, products, weights):
    n = len(word)
    need(type(pole) is int and 0 <= pole < n, "pole")
    need(len(profile) == 15 and set(profile) <= set("0123"), "multiplicities")
    need(sum(map(int, profile)) == 19 and word.startswith("A"), "profile or initial mark")
    need(all(c in ABC + ABC.lower() for c in word), "split name")
    types = [ABC.index(c.upper()) for c in word]
    deficits = [int(m)-types.count(i) for i, m in enumerate(profile)]
    need(set(deficits) <= {0, 2} and not deficits[types[pole]], "missing pair or nonsimple pole")
    need(integers(weights), "moment weights")
    cursor = 0
    missing = [i for i, u in enumerate(deficits) if u]
    # Four independent coefficient differences, then n-2 gaps and the midpoints.
    size = 4 + n-2
    mid = dict(zip(missing, range(size, size+len(missing))))
    size += len(missing)
    seventh = [0]*5
    disc = Counter()
    records = []
    positive_count = n-2
    for b in contrasts:
        need(len(b) == 5 and integers(b) and sum(b) == 0 and any(b), "contrast")
        f = list(b) + [i+j for i, j in combinations(b, 2)]
        a = f[types[pole]]
        degree = 9 - sum(int(m) for m, val in zip(profile, f) if val == 0)
        # Finite roots have ranks 1,...,n-1. Rank 1 is the origin.
        forced = sorted((i-pole) % n for i, t in enumerate(types) if i != pole and not f[t])
        hidden = [i for i in missing if f[i] == 0]
        samples = []
        for i, t in enumerate(types):
            if i == pole or not f[t]:
                continue
            rank = (i-pole) % n
            neg = (f[t] < 0) ^ word[i].islower() ^ word[pole].islower() ^ (i > pole)
            # Divide the observed value by the sign of the monic removed product.
            neg ^= bool(sum(h > rank for h in forced) % 2)
            samples.append((rank, neg))
        if a:
            samples.extend(((0, (a < 0) ^ bool(degree % 2)), (n, a < 0)))
        need(samples, "no visible sign")
        samples.sort()
        windows = [(i, j) for (i, s), (j, t) in zip(samples, samples[1:]) if s != t]
        # On the outside arc the closed sign test is forced precisely
        # when the number of bounded sign changes differs in parity
        # from the residual degree. Saturation permits at most one extra.
        outside = (not a and degree == len(windows)+1)
        need(outside or len(windows) == degree, "saturation")
        need(len(forced)+2*len(hidden)+len(windows) == 8+bool(a)-int(outside),
             "number of roots listed")
        sign = -1 if samples[-1][1] else 1
        need(cursor + 1 + int(outside) <= len(weights), "short weight list")
        weight = weights[cursor]
        cursor += 1
        edge = None
        if outside:
            other = weights[cursor]
            cursor += 1
            need(weight >= 0 and other >= 0, "negative outside multiplier")
            edge = (samples[-1][0], samples[0][0], other)
            scale = sign*(weight+other)
        else:
            scale = (4*a if a else -1)*weight
        records.append((a, b, forced, hidden, windows, size, sign, weight, edge))
        size += len(windows)
        positive_count += sum(int(i > 0) + int(j < n) for i, j in windows)
        positive_count += int(not a and not outside)
        for j in range(5):
            seventh[j] += scale*b[j]
        for i in hidden:
            disc[i] += weight*a*a
    need(cursor == len(weights), "long weight list")
    need(not any(seventh), "seventh coefficients")
    need(all(x >= 0 for x in disc.values()), "missing pair sign")
    need(products, "no positive term")
    for i, j, mult in products:
        need(integers([i, j, mult]) and 0 <= i <= j < positive_count and mult > 0,
             "positive product")

    def evaluate(v, first_only=False):
        positive = list(v[4:4+n-2])
        t = [None, 0]
        for gap in positive:
            t.append(t[-1]+gap)
        linear = []
        q = 0
        for a, b, marks, hidden, ranges, offset, sign, weight, edge in records:
            sigma = sum(s*x for s, x in zip(b[1:], v[:4]))
            roots = [t[i] for i in marks]
            for i in hidden:
                roots.extend([v[mid[i]]]*2)
            for k, (i, j) in enumerate(ranges):
                root = v[offset+k]
                roots.append(root)
                if i:
                    positive.append(root-t[i])
                if j < n:
                    positive.append(t[j]-root)
            total = sum(roots)
            if a:
                linear.append(a*total-sigma)
                # Replacing each missing pair by its midpoint twice leaves
                # a nonnegative correction, checked above via disc.
                q += weight * 2*a*a * (sum(x*x for x in roots)-total*total)
            elif edge:
                # After removing the seven known roots, the remaining
                # factor is tau-sigma*(total+t), even for a root at infinity.
                # It has the last corrected sign throughout the sampled hull.
                last, first, other = edge
                q -= sign*sigma*((weight+other)*total + weight*t[last] + other*t[first])
            else:
                positive.append(-sign*sigma)
                q += weight*sigma*total
        if first_only:
            return linear
        need(not any(linear) and len(positive) == positive_count, "kernel or strict indexing")
        q += sum(m*positive[i]*positive[j] for i, j, m in products)
        need(q == 0, "nonzero quadratic on kernel")

    columns = []
    for i in range(size):
        e = [0]*size
        e[i] = 1
        columns.append(evaluate(e, True))
    basis = kernel(columns)
    for v in basis:
        evaluate(v)
    for u, v in combinations(basis, 2):
        evaluate([i+j for i, j in zip(u, v)])
    return any(disc.values())


def verify_all(rows, records):
    assigned = {}
    stats = Counter()
    for line, p, w, targets, pole, contrasts, products, weights in records:
        need(type(line) is int and 1 <= line <= len(rows) and tuple(rows[line-1]) == (p, w),
             "representative")
        orbit = images(p, w)
        expected = [k for k, (q, z) in enumerate(rows, 1) if q == p and z in orbit]
        need(integers(targets) and line in targets and targets == expected, "signed orbit")
        need(all(i not in assigned for i in targets), "overlap")
        stats["quadratic"] += int(check(p, w, pole, contrasts, products, weights))
        stats["products"] += len(products)
        assigned.update(dict.fromkeys(targets, line))
    return assigned, stats


if __name__ == "__main__":
    rows = [line.split() for line in Path(sys.argv[1]).read_text(encoding="ascii").splitlines()]
    records = [json.loads(s) for s in Path(sys.argv[2]).read_text(encoding="ascii").splitlines()]
    covered, stats = verify_all(rows, records)
    print(len(records), "certificates cover", len(covered), "orders.", dict(stats))
    print(sorted(Counter(rows[i-1][0] for i in covered).items()))
