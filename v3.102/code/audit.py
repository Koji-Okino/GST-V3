"""Verify a binary certificate by multiplying powers of positive quantities.

Use the affine rank sets of second.py. Four slots in each open gap suffice
for all weak orders of four points, even when a tie is possible. Count each
ordered quadruple once across the dictionary and the internal nodes.
"""
import json
import sys
from collections import Counter
from functools import lru_cache
from pathlib import Path

import second
from second import need, integers


def frozen(obj):
    """Turn a JSON array into a tuple, disallowing floats and booleans."""
    if type(obj) is list:
        return tuple(map(frozen, obj))
    need(type(obj) in (str, int), "unexpected scalar")
    return obj


def bracket(a, b):
    need(a != b, "zero bracket")
    return ("bracket", min(a, b), max(a, b))


def power(row, factors, exponent):
    for factor, value in factors.items():
        row[factor] += value * exponent


def integer(row, value, exponent):
    x = abs(value)
    need(1 <= x <= 600, "numeric factor")
    p = 2
    while x > 1:
        while x % p == 0:
            row[p] += exponent
            x //= p
        p += 1


@lru_cache(maxsize=4096)
def check_bound(i, j, m):
    need(integers([i, j, m]) and 0 <= i <= 16384 and 0 <= j <= 16384
         and i + j and 0 <= m <= 32768, "powers")
    # The maximum of x^i (1-x)^j on [0,1] is attained at i/(i+j).
    # The zero exponent contributes 1, including at an endpoint.
    need((i**i * j**j << m) <= (i+j)**(i+j), "invalid dyadic bound")


def verify(rows, rec):
    number, profile, word, members, vectors, comparisons, keys, root = rec
    need(type(number) is int and 1 <= number <= len(rows)
         and list(rows[number-1]) == [profile, word], "input row")
    orbit = second.images(profile, word)
    ids = [i for i, (p, w) in enumerate(rows, 1) if p == profile and w in orbit]
    need(integers(members) and members == ids and number in ids
         and {rows[i-1][1] for i in ids} == orbit and len(ids) == len(orbit), "orbit")
    labels, ranks, contrasts = second.positions(profile, word, vectors)
    n = len(word)

    def relation(jobs, weights):
        need(len(set(jobs)) == len(jobs) == len(weights) == 3
             and integers(jobs) and integers(weights)
             and all(0 <= j < len(vectors) for j in jobs)
             and all(1 <= abs(w) <= 100 for w in weights), "dependence data")
        for col in zip(*(vectors[j] for j in jobs)):
            need(sum(c*w for c, w in zip(col, weights)) == 0, "dependence")

    constraints = []
    for u, v, jobs, weights in comparisons:
        relation(jobs, weights)
        constraints.append(second.restriction(u, v, jobs, weights, contrasts, ranks, n))
    need(len(constraints) == len(set(constraints)), "duplicate comparison")
    placements = {}

    def unmarked(name):
        need(type(name) is str and len(name) == 1, "split name")
        h = second.ALPHABET.index(name)
        need(profile[h] == '2' and h not in labels, "unmarked quadratic")
        return h

    def evaluate(row, j, point, exponent, omit=(), derivative=False):
        """Add a factored evaluation, dropping only the simple zero for a derivative."""
        row["scale", j] += exponent
        item = contrasts[j]
        for h in item.split.difference(omit):
            if h not in labels:
                row["value", h, point] += exponent
            else:
                for t, letter in enumerate(labels):
                    if letter == h and not (derivative and t == point):
                        row[bracket(point, t)] += exponent
        for r in item.extra:
            row[bracket(point, r)] += exponent

    def equation(key):
        row = Counter()
        if key[0] == "r":
            _, jobs, weights, side, u = key
            relation(jobs, weights)
            need(integers((side, u)) and 0 <= side < 3
                 and u in contrasts[jobs[side]].extra, "residual index")
            left, right = [s for s in range(3) if s != side]
            # A triple zero after removing common factors would put
            # three residuals in a single slot.
            def domain(s):
                return set().union(*(ranks[r] for r in contrasts[jobs[s]].extra))
            need(not (ranks[u] & domain(left) & domain(right)), "possible triple zero")
            common = set.intersection(*(contrasts[j].split for j in jobs))
            for s, e in ((left, 1), (right, -1)):
                evaluate(row, jobs[s], u, e, common)
                integer(row, weights[s], e)
            return row

        kind, j, target = key
        need(type(j) is int and 0 <= j < len(vectors), "contrast index")
        item = contrasts[j]
        if kind == "m":
            need(type(target) is int and 0 <= target < n and item.value[target]
                 and all(5*target not in ranks[t] for t in item.extra), "visible mark")
            evaluate(row, j, target, 1)
            row["mark", target] -= 1
            integer(row, item.value[target], -1)
        else:
            need(kind == "h", "equation type")
            h = unmarked(target)
            need(h not in item.split, "invisible quadratic")
            # The product runs over both roots, retaining multiplicity.
            integer(row, sum(vectors[j][int(i)-1] for i in second.LABELS[h]), -2)
            row["amplitude", h] -= 1
            row["scale", j] += 2
            for t, label in enumerate(labels):
                if label in item.split:
                    row["value", h, t] += 1
            for r in item.extra:
                row["value", h, r] += 1
            for k in item.split.difference(labels):
                row["resultant", min(h, k), max(h, k)] += 1
        return row

    def ratio(key):
        """Represent the ratio of a positive sum to one of its summands."""
        row = Counter()
        if key[0] == "der":
            _, g, jobs, weights, main, part, flag = key
            relation(jobs, weights)
            need(integers((g, main, part, flag)) and flag == -1 and 0 <= g < n
                 and len({main, part}) == 2 and {main, part} < {0, 1, 2}, "derivative")
            signs = []
            for j, w in zip(jobs, weights):
                item = contrasts[j]
                need(not item.value[g] and all(5*g not in ranks[r] for r in item.extra),
                     "zero need not be simple")
                # Cross each removed mark through g from the preceding
                # visible mark. The preceding half-turn has the opposite sign.
                k = next(x for x in range(g-1, g-n, -1) if item.value[x % n])
                signs.append(w * item.value[k % n] * (-1)**(g-k+int(k < 0)))
            need(all(signs[i]*signs[main] < 0 for i in range(3) if i != main),
                 "derivative signs")
            for side, e in ((main, 1), (part, -1)):
                evaluate(row, jobs[side], g, e, derivative=True)
                integer(row, weights[side], e)
        else:
            a, b, c, d, i, j = key
            need(integers(key) and (i, j) in ((1, 0), (0, 1)), "four-point side")
            ids = (a, b, c, d)
            if ids not in placements:
                placements[ids] = second.orders(ids, ranks, n, constraints)
            row[bracket(a, c)] += 1
            row[bracket(b, d)] += 1
            x, y = (b, d) if i else (d, b)
            row[bracket(a, x)] -= 1
            row[bracket(c, y)] -= 1
        return row

    def paired(a, b):
        first, other = ratio(a), ratio(b)
        if a[0] == "der":
            need(a[:5] == b[:5] and a[5] != b[5], "complementary derivatives")
        else:
            need(a[:4] == b[:4] and a[4:] == (1, 0) and b[4:] == (0, 1),
                 "complementary sides")
        return first, other

    def assumption(key):
        if key[0] == "p":
            _, side = key
            row = Counter({2: 1})
            row.subtract(ratio(side))
            return row
        name, t, j, k, exponent = key
        h = unmarked(name)
        need(integers((t, j, k, exponent)) and exponent == 2
             and len({t, j, k}) == 3 and 0 <= min(t, j, k) and max(t, j, k) < n,
             "triangle")
        return Counter({2: 2, ("value", h, j): 1, ("value", h, t): -1,
                        bracket(k, t): 2, bracket(j, k): -2})

    def factorization(key):
        kind = key[0]
        if kind in ("m", "r", "h"):
            return equation(key)
        if kind == "split":
            _, cut = key
            return assumption(cut)
        if kind in ("pl", "pu"):
            _, prime, m = key
            lo = kind == "pl"
            need(prime == 3 and m == (405 if lo else 406) and
                 2**405 < 3**256 < 2**406, "bound for 3")
            return Counter({3: 256 if lo else -256, 2: -m if lo else m})
        need(kind == "t", "dictionary tag")
        _, a, b, i, j, m = key
        check_bound(i, j, m)
        first, other = paired(a, b)
        row = Counter({2: -m})
        power(row, first, i)
        power(row, other, j)
        return row

    keys = frozen(keys)
    need(len(set(keys)) == len(keys), "duplicate dictionary entry")
    factors = [factorization(key) for key in keys]
    stats, used = Counter(), set()
    stack = [(root, frozenset(), 0)]
    while stack:
        node, active, depth = stack.pop()
        stats["depth"] = max(stats["depth"], depth)
        need(type(node) is list and node, "empty node")
        if node[0] == "branch":
            _, alternatives, left, right = node
            a, b = frozen(alternatives)
            if a[0] == "p":
                need(b[0] == "p" and len(a) == len(b) == 2, "ratio split")
                paired(a[1], b[1])
                stats["derivative" if a[1][0] == "der" else "four-point"] += 1
            else:
                assumption(a)
                assumption(b)
                name, t, j, k, e = a
                need(b == (name, t, k, j, e), "triangle split")
                stats["triangle"] += 1
            stack.append((right, active.union([b]), depth+1))
            stack.append((left, active.union([a]), depth+1))
            continue
        value = Counter()
        for index, weight in node:
            need(integers((index, weight)) and 0 <= index < len(keys) and weight,
                 "term index or power")
            key = keys[index]
            need(weight > 0 or key[0] in ("m", "h", "r"), "negative inequality power")
            if key[0] == "split":
                need(key[1] in active, "inactive assumption")
            used.add(index)
            power(value, factors[index], weight)
        # The product is at least one, yet equals a negative power of two.
        need(value[2] < 0 and all(v == 0 for p, v in value.items() if p != 2),
             "leaf does not force a contradiction")
        stats["leaves"] += 1
        stats["terms"] += len(node)
    need(len(used) == len(keys), "unused dictionary entries")
    need(stats["leaves"] == 1 + stats["triangle"] + stats["four-point"] + stats["derivative"],
         "binary node count")
    summary = {"quadruples": len(placements), "placements": sum(placements.values())}
    return (ids, len(vectors), len(ranks)-n, len(comparisons), len(keys),
            dict(sorted(stats.items())), summary)


if __name__ == "__main__":
    data = Path(__file__).resolve().parents[1] / "data"
    if len(sys.argv) == 1:
        source, certs = data / "survivors.txt", sorted(data.glob("tree_*.json"))
    elif len(sys.argv) >= 3:
        source, certs = Path(sys.argv[1]), list(map(Path, sys.argv[2:]))
    else:
        raise SystemExit("Usage: python3 -B audit.py [INPUT TREE ...]")
    need(certs, "missing certificate")
    rows = [line.split() for line in source.read_text(encoding="ascii").splitlines()]
    for cert in certs:
        print(cert.name, verify(rows, json.loads(cert.read_text(encoding="ascii"))))
