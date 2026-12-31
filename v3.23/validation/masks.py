"""Recheck the small-height reductions of Section 7 by parallel reachability.

Each bit denotes a complete local assignment. Recover the interval, its rows
and both graphs from the cell sets. No GST module, local diameter table or
single-assignment search is used. The plan checks here use the costs and
row conditions verified from the actual walks by the two main checkers.
"""
from collections import Counter, defaultdict
from functools import cache
from itertools import product
from pathlib import Path
from math import prod
import json
import resource

if not __debug__:
    raise RuntimeError('Keep assertions enabled')
resource.setrlimit(resource.RLIMIT_AS, (27_500_000_000,) * 2)
ROOT = Path(__file__).resolve().parents[1]


def read(name):
    return json.loads((ROOT / name).read_bytes())


V = {r['id']: frozenset(r['cells'])
     for r in read('parent/parent/parent/data/vertices.json')}
interval = sorted(i for i in V if V[443] <= V[i] <= V[571])
below = {i: {j for j in interval if V[j] < V[i]} for i in interval}
children = {i: sorted(j for j in below[i] if not any(
    j in below[k] for k in below[i])) for i in interval}


@cache
def paths(i, j):
    if i == j:
        return ((j,),)
    return tuple((i,) + p for k in children[i] if V[j] <= V[k] for p in paths(k, j))


def components(i, j):
    rest = {k for k in below[i] if j in below[k]}
    while rest:
        queue = [min(rest)]
        rest.remove(queue[0])
        for v in queue:
            new = {u for u in rest if v in below[u] or u in below[v]}
            rest -= new
            queue.extend(new)
        yield sorted(queue)


P = paths(571, 443)
long = [i for i, p in enumerate(P) if len(p) == 10]
middle = [i for i, p in enumerate(P) if len(p) == 9]
assert (len(P), len(long), len(middle)) == (388, 293, 90)
# Use the global row numbers, but derive each local menu from the poset.
book = read('parent/parent/parent/data/bridges.json')
indices = {(r['upper'], r['lower']): n for n, r in enumerate(book)}
menus = {}
for i in interval:
    for j in sorted(below[i]):
        parts = list(components(i, j))
        if len(parts) < 2:
            continue
        assert len(parts) == 2
        row = indices[i, j]
        assert parts == book[row]['components']
        groups = [[p for p in paths(i, j) if p[1] in c] for c in parts]
        menus[row] = list(product(*groups))
        assert list(map(list, menus[row][0])) == book[row]['sides']
rows = sorted(r for r, opts in menus.items() if len(opts) > 1)
assert rows == [626, 631, 689, 705, 718, 725, 736, 745, 756]
radices = [len(menus[r]) for r in rows]
N = prod(radices)
assert N == 16384
ALL = (1 << N) - 1
select = {}
for j, r in enumerate(rows):
    block = prod(radices[j+1:])
    # Repeat one selected block in every period of this digit.
    for a in range(radices[j]):
        select[r, a] = (ALL // ((1 << (block * radices[j])) - 1)
                        * ((1 << block) - 1)) << (a * block)
    assert sum(select[r, a] for a in range(radices[j])) == ALL

# A local move substitutes a subpath. In the marked graph, substitute
# directly in the left or right fragment, retaining the shared vertex.
rules = defaultdict(list)
for r, menu in menus.items():
    for a, (p, q) in enumerate(menu):
        mask = select.get((r, a), ALL)
        rules[p].append((q, mask))
        rules[q].append((p, mask))


@cache
def edits(p):
    out = []
    for i in range(len(p)):
        for j in range(i + 3, min(i + 5, len(p)) + 1):
            for q, mask in rules.get(p[i:j], ()):
                out.append((p[:i] + q + p[j:], mask))
    return out


position = {p: i for i, p in enumerate(P)}
cuts = {(i, k): (p[:k+1], p[k:]) for i, p in enumerate(P) for k in range(len(p))}
code = {x: j for j, x in enumerate(cuts.values())}
assert len(code) == 3780
local = [[(position[q], b) for q, b in edits(p)] for p in P]
marked, shifts = [], []
for left, right in cuts.values():
    adj = [(code[q, right], b) for q, b in edits(left)]
    adj.extend((code[left, q], b) for q, b in edits(right))
    marked.append(adj)
    moves = []
    if len(left) > 1:
        moves.append(code[left[:-1], left[-2:-1] + right])
    if len(right) > 1:
        moves.append(code[left + right[1:2], right[1:]])
    shifts.append(moves)
for g in (local, marked):
    assert all((i, b) in g[j] for i, a in enumerate(g) for j, b in a)
assert all(i in shifts[j] for i, a in enumerate(shifts) for j in a)


def layers(graph, start, bits, limit, m=0):
    """Yield cumulative reachability at each cost. Expand a bit only on arrival."""
    reached = [0] * len(graph)
    pending = [defaultdict(int) for _ in range(limit + 1)]
    pending[0][start] = bits
    for t, due in enumerate(pending):
        for u, offered in due.items():
            new = offered & ~reached[u]
            if not new:
                continue
            reached[u] |= new
            if t < limit:
                for v, allow in graph[u]:
                    take = new if allow == ALL else new & allow
                    if take:
                        pending[t+1][v] |= take
            if m and t + m <= limit:
                for v in shifts[u]:
                    pending[t+m][v] |= new
        due.clear()
        yield t, reached


forced = [[(v, b) for v, b in adj if b == ALL] for adj in local]
assert sum(map(len, forced)) == 1760
exception = {}
for i in long:
    for t, reached in layers(forced, i, 1, 18):
        if t == 16:
            for j in long:
                if i < j and not reached[j]:
                    exception[i, j] = 18
        if t == 17:
            for j in long:
                if (i, j) in exception and reached[j]:
                    exception[i, j] = 17
    assert all(reached[j] for j in long)
assert Counter(exception.values()) == {17: 15, 18: 2}
print('PASS 42778 long pairs, 17 forced exceptions (15 at 17, 2 at 18)', flush=True)

# Derive every assignment's diameter and the mixed obligations.
diam18 = over16 = 0
actual, mixed = {}, {}
for i in range(len(P)):
    for t, reached in layers(local, i, ALL, 18):
        if t == 16:
            for mask in reached:
                over16 |= ALL ^ mask
        if t in (16, 17):
            for p, q in exception:
                if p == i:
                    actual[p, q, t] = ALL ^ reached[q]
        if t == 17:
            for mask in reached:
                diam18 |= ALL ^ mask
            if i in middle:
                for j in long:
                    if reached[j] != ALL:
                        mixed[i, j] = ALL ^ reached[j]
    assert all(mask == ALL for mask in reached)
assert over16 == ALL and diam18.bit_count() == 15912
print('PASS all local distances at most 18, diameters 17 and 18 in 472 and 15912 assignments', flush=True)

# Read asserted targets only after recovering the unmarked distances.
caps = Counter()
strict = Counter()
requests = defaultdict(Counter)
signs = Counter()
lines = (ROOT / 'data/census.txt').read_text().splitlines()
assert len(lines) == N
for n, digits in enumerate(product(*map(range, radices))):
    fields = lines[n].split()
    bit = 1 << n
    assert fields[0] == ''.join(map(str, digits))
    assert all(bit & select[r, a] for r, a in zip(rows, digits))
    d = 17 + int(bool(diam18 & bit))
    assert int(fields[1]) == d
    word = '>' if d == 18 else '='
    for m in (1, 2, 3):
        p, k, q, l, cost = map(int, fields[5*m-3:5*m+2])
        if m == 1:
            assert cost in (8+d, 9+d)
            caps[cost] |= bit
        else:
            assert cost in (0, 9*m+17)
        if cost:
            requests[m, code[cuts[p, k]]][code[cuts[q, l]], cost] |= bit
        else:
            assert (p, k, q, l) == (-1,) * 4
            strict[m] |= bit
        word += '<' if cost < 9*m+17 else '=' if cost == 9*m+17 else '>'
    word += '<'
    assert fields[-2:] == [word, str(word.index('<'))]
    assert (word[1] == '>') == (word[3] == '=')
    signs[word] += 1

# Test the full set of 68 uniform certificates and the two smaller caps.
covered = Counter()
uniform = set()
for entry in read('data/plans.json'):
    if entry['ideal'] != 'III':
        continue
    p, q = entry['pair']
    C, H = entry['cost'], entry['slope']
    applicable = ALL
    for r, a in entry['rows'].items():
        applicable &= select[int(r), a]
    if entry['m'] == 4:
        assert set(entry['rows']) == {'725', '745'} and H == 16
        assert C <= (38 if exception[p, q] == 18 else 40)
        uniform.add((p, q, entry['rows']['725'], entry['rows']['745']))
    for m in (2, 3):
        if C + m*H <= 2*(9*m+16) + 1:
            covered[m, p, q] |= applicable
assert uniform == {(p, q, a, b) for p, q in exception for a, b in product(range(2), repeat=2)}
for m in (2, 3):
    for p, q in exception:
        assert not (strict[m] & ~covered[m, p, q])
extra = {}
for (i, j), affected in mixed.items():
    need = strict[2] & affected
    if need:
        assert not (need & ~covered[2, i, j])
        extra[i, j] = need.bit_count()
assert extra == {(145, 130): 1076, (145, 340): 528, (370, 1): 1580}
print('PASS 68 uniform certificates, 3184 required mixed pairs and both strict caps', flush=True)

# At height one, only cuts summing to nine can still exceed the cap.
tests = defaultdict(Counter)
counts = Counter()
for cap in (25, 26):
    improve = caps[cap] & (diam18 if cap == 26 else ALL ^ diam18)
    for p, q in exception:
        need = improve & actual[p, q, cap-9]
        if need:
            counts[cap] += 10 * need.bit_count()
            for k in range(10):
                tests[code[cuts[p, k]]][code[cuts[q, 9-k]], cap] |= need
assert counts == {25: 510, 26: 118240} and sum(counts.values()) == 118750
for start, targets in tests.items():
    bits = 0
    for mask in targets.values():
        bits |= mask
    for t, reached in layers(marked, start, bits, max(c for _, c in targets), 1):
        for (end, cap), mask in targets.items():
            if t == cap:
                assert not (mask & ~reached[end])
print('PASS balanced cuts', sum(counts.values()), 'at caps 25 and 26:', counts[25], counts[26], flush=True)

# Check equality by reachability at the target and failure one unit before.
witnesses = Counter()
for (m, start), targets in requests.items():
    bits = 0
    for mask in targets.values():
        bits |= mask
        witnesses[m] += mask.bit_count()
    for t, reached in layers(marked, start, bits, max(c for _, c in targets), m):
        for (end, cost), mask in targets.items():
            if t == cost - 1:
                assert not (mask & reached[end])
            if t == cost:
                assert not (mask & ~reached[end])
assert witnesses == {1: 16384, 2: 14336, 3: 5216}
assert signs == {'>>==<': 5216, '>==<<': 8972, '>=<<<': 1724,
                 '===<<': 148, '==<<<': 313, '=<<<<': 11}
print('PASS 35936 marked witnesses, six patterns and assignment-wise equivalence')
