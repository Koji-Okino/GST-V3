"""Additional release checks for GST v3.19. Run with python3 -B validation/check_tables.py.

Only reads published data and manuscript sources. Takes the v3.18 census and
the v3.17 source templates as given. Uses sink-to-source propagation and
integer evaluations of scaled exponential generating functions, with an
explicit carry bound. No modules from the research programs are imported.
"""
from collections import Counter
from itertools import product
import json
from math import factorial, prod
from pathlib import Path
import resource

if not __debug__:
    raise SystemExit("Run with assertions enabled")
LIMIT = 27_500_000_000
resource.setrlimit(resource.RLIMIT_AS, (LIMIT, LIMIT))
BASE = Path(__file__).resolve().parents[1]


def read(path):
    return json.loads((BASE / path).read_bytes())


def violations(labels):
    assert len(labels) == len(set(labels)) == 45
    assert all(type(x) is int and 0 <= x < 64 for x in labels)
    return frozenset(i for i, cell in enumerate(cells)
                     if len({labels[j] % (1 << (len(cell)-1).bit_length())
                             for j in cell}) < len(cell))


# Reconstruct cell IDs from Section 1.
states = [(a, b) for a in range(9) for b in range(a, 9)]
family = set()
for c in range(9):
    for d in range(min(4, c) + 1):
        family.add(tuple(i for i, (a, b) in enumerate(states) if d <= a <= b <= c))
        for row in range(c, 9):
            family.add(tuple(i for i, (a, b) in enumerate(states) if b == row and d <= a <= c))
cells = sorted((s for s in family if len(s) > 1), key=lambda s: (len(s), s))
assert len(cells) == 140 and len(cells[139]) == 45

census = read("parent/data/records.json")
templates = read("parent/parent/examples/templates.json")
lookup = {tuple(r["side"]): r["id"] for r in census}
positions = [i for i in range(19) if any(len(t[i]) > 1 for t in templates)]
assert len(positions) == 12 and len(lookup) == 14
cap_rows = {name: [lookup.get(tuple(t[i])) for i in positions]
            for name, t in zip(("I", "II", "III"), templates, strict=True)}
for t in templates:
    assert all(len(side) == 1 or tuple(side) in lookup for side in t)
tex = (BASE / "paper.tex").read_text(encoding="utf-8")
ja = (BASE / "PROOF_ja.md").read_text(encoding="utf-8")
assert "Position & " + " & ".join(map(str, positions)) in tex
assert "| 位置 | " + " | ".join(map(str, positions)) + " |" in ja
for name, row in cap_rows.items():
    assert " & ".join([name] + [str(c) if c is not None else "--" for c in row]) in tex
    assert "| " + " | ".join([name] + [str(c) if c is not None else "—" for c in row]) + " |" in ja
print("PASS source-to-cap map in both manuscripts", cap_rows)

roots, tops, patterns = {}, {}, {}
for cap in census:
    i = cap["id"]
    roots[i] = set()
    for record in cap["patterns"]:
        v = violations(record["labels"])
        assert v == frozenset(record["failures"])
        roots[i].add(v)
        patterns[v] = record
    tops[i] = frozenset(cap["cap"])
    assert len(roots[i]) == len(cap["patterns"])
assert sum(map(len, roots.values())) == 563 and len(patterns) == 538
for i, top in tops.items():
    assert top in roots[i] and roots[i] == {w for w in patterns if w <= top}

# Build upper neighbours by inclusion, then propagate terminal counts upward.
ordered = sorted(patterns, key=len)
above = {v: {w for w in patterns if v < w} for v in ordered}
next_up = {v: {w for w in above[v] if not any(u < w for u in above[v])} for v in ordered}
sinks = set(patterns).difference(*above.values())
ends = {v: {t for t in sinks if t <= v} for v in ordered}
for v in ordered:
    assert len(ends[v]) == len(patterns[v]["endpoints"])
    assert bool(patterns[v]["unreduced"]) == (v not in sinks)


def propagate(graph):
    paths = {v: Counter({0: 1}) if v in sinks else Counter() for v in ordered}
    for v in ordered:
        for w in graph[v]:
            paths[w].update({n + 1: count for n, count in paths[v].items()})
    return paths


strict, saturated = propagate(above), propagate(next_up)
height = {v: max(strict[v]) for v in ordered}
for v in ordered:
    assert height[v] == max(saturated[v])
    assert set(strict[v]) == ({0} if v in sinks else set(range(1, height[v] + 1)))
for i, top in tops.items():
    entries = [i, len(roots[i]), height[top],
               max(height[v] for v in roots[i] if len(ends[v]) == 1)]
    lengths = sorted(saturated[top])
    assert '&'.join(map(str, entries)) + '&$' + ','.join(map(str, lengths)) + '$' in tex
    assert '| ' + ' | '.join(map(str, entries)) + ' | ' + ', '.join(map(str, lengths)) + ' |' in ja
print("PASS 563 labels and all 14 cap rows, including saturated length gaps")

# Fixed reduced entries make unit factors. The common part at position 11 is
# the fixed II entry. Position 6 contributes the smaller I factor.
rows = {name: {p: roots[c] for p, c in zip(positions, row) if c is not None}
        for name, row in cap_rows.items()}
assert rows["I"][6] < rows["II"][6] and 11 not in rows["II"]
rows["intersection"] = {**rows["II"], 6: rows["I"][6]}
outside = {**rows["II"], 6: rows["II"][6] - rows["I"][6]}
assert len(outside[6]) == 16
maxima = {}
for name, factors in rows.items():
    candidates = {}
    for p, options in factors.items():
        single = [v for v in options if len(ends[v]) == 1]
        h = max(height[v] for v in single)
        candidates[p] = [v for v in single if height[v] == h]
    maxima[name] = sum(height[choices[0]] for choices in candidates.values())
    if name == "I":
        winners = list(product(*candidates.values()))
        assert len(winners) == len({frozenset(w) for w in winners}) == 20
        for w in winners:
            assert sum(v not in sinks for v in w) == 12 and sum(height[v] for v in w) == 39
            assert all(len(ends[v]) == 1 for v in w)
assert [maxima[n] for n in cap_rows] == [39, 34, 32]
print("PASS all 20 one-endpoint maximizers at (12,39), ideal maxima", maxima)

def integer_product(factors):
    """Recover nonnegative coefficients in a base larger than their total."""
    base = prod(sum(f.values()) for f in factors) + 1
    value = prod(sum(x * base**d for d, x in f.items()) for f in factors)
    coefficients = []
    while value:
        value, remainder = divmod(value, base)
        coefficients.append(remainder)
    assert sum(coefficients) == base - 1
    return coefficients


def histories(row, table):
    # Multiply ordinary polynomials after clearing each local EGF denominator.
    factors, denom = [], 1
    for options in row.values():
        counts = Counter()
        for v in options:
            counts.update(table[v])
        scale = factorial(max(counts))
        denom *= scale
        factors.append({d: n * (scale // factorial(d)) for d, n in counts.items()})
    out = []
    for k, x in enumerate(integer_product(factors)):
        n, r = divmod(x * factorial(k), denom)
        assert r == 0
        out.append(n)
    return out


def combine(values, signs):
    return [sum(sign * (p[k] if k < len(p) else 0) for sign, p in zip(signs, values, strict=True))
            for k in range(max(map(len, values)))]


def compare(p, ref):
    a = next(k for k, n in enumerate(p) if n)
    assert min(p[a:]) > 0
    assert ref == dict(coefficients=p, minimum=a, maximum=len(p)-1, total=sum(p),
                       shortest_count=p[a], longest_count=p[-1])


published = read("data/histories.json")
for kind, table in [("strict", strict), ("saturated", saturated)]:
    for name, row in cap_rows.items():
        fixed_source = {p: {tops[c]} for p, c in zip(positions, row) if c is not None}
        p = histories(fixed_source, table)
        compare(p, published["source_histories"][kind][name])
        if kind == "strict":
            count = prod(len(ends[next(iter(options))]) for options in fixed_source.values())
            assert p[len(fixed_source)] == factorial(len(fixed_source)) * count
    totals = {name: histories(factors, table) for name, factors in rows.items()}
    for name, p in totals.items():
        compare(p, published["ideal_histories"][kind][name])
    partition = [totals["I"], histories(outside, table), totals["III"]]
    for p, ref in zip(partition, published["disjoint_class_histories"][kind], strict=True):
        compare(p, ref)
    union = combine([totals[name] for name in ("I", "II", "intersection", "III")], [1,1,-1,1])
    assert union == combine(partition, [1,1,1])
    assert len(union) == 59 and union[0] == 1843200
    compare(union, published["union_histories"][kind])
    assert str(sum(union)) in tex and str(sum(union)) in ja
    print("PASS", kind, "sources, ideals, disjoint classes and union, total", sum(union))

# Encode (distance, height) as a single exponent 59*distance + height.
# No exponent ambiguity is possible: each product has total height at most 58.
for key in ["profile_distance_distribution", "degree_one_distance_distribution"]:
    pieces = []
    for row in (rows["I"], outside, rows["III"]):
        assert sum(max(height[v] for v in options) for options in row.values()) <= 58
        factors = [Counter(59 * (v not in sinks) + height[v] for v in options
                           if key.startswith("profile") or len(ends[v]) == 1)
                   for options in row.values()]
        pieces.append(integer_product(factors))
    p = combine(pieces, [1, 1, 1])
    actual = [[*divmod(i, 59), x] for i, x in enumerate(p) if x]
    assert actual == published[key]
    print("PASS", key, len(actual), "pairs,", sum(p), "profiles")

# Construct the interval from the v3.18 table before consulting its certificate.
B = frozenset([6, 18, 19, 27, 43, 49, 63, 64, 69, 73, 78, 109])
T = frozenset([18, 27, 63, 109])
interval = {v for v in roots[0] if T <= v <= B}
assert len(interval) == 14 and T in sinks and patterns[T]["endpoints"] == [48]
children = {w: {v for v in interval if w in next_up[v]} for w in interval}
certificate = read("data/non_graded.json")
assert len(certificate["interval"]) == len(interval)
assert {violations(r["labels"]) for r in certificate["interval"]} == interval
for record in certificate["interval"]:
    v = violations(record["labels"])
    assert v == frozenset(record["failures"])
    assert children[v] == set(map(frozenset, record["covers"]))


def chains(v):
    if v == T:
        yield [T]
    for u in children[v]:
        for tail in chains(u):
            yield [v] + tail


branches = {}
for w in children[B]:
    branches[tuple(sorted(B-w))] = sorted(sum(1 for _ in chains(u)) for u in children[w])
assert branches == {(43,49,64,78): [1], (19,): [2,2,2], (6,): [1,2]}
paths = list(chains(B))
assert Counter(len(path)-1 for path in paths) == {3: 1, 4: 9}
assert all(len(path) == (4 if len(B-path[1]) == 4 else 5) for path in paths)
pair = [read("examples/same_endpoint_" + str(n) + ".json") for n in (3,4)]
assert pair[0]["records"] == pair[1]["records"]
assert pair[0]["final_profile"] == pair[1]["final_profile"]
for example in pair:
    assert violations(example["records"][7]["labels"]) == B
    path = [B] + [violations(move["labels"]) for move in example["steps"]]
    assert path in paths
    assert [frozenset(step["before"]) for step in example["steps"]] == path[:-1]
print("PASS fourteen-set interval, first-deletion branches", dict(sorted(branches.items())))
print("PASS same endpoints, one three-step chain and nine four-step chains")
