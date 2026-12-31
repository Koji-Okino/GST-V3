"""Trace branch premises and relate two enumerations of four-point checks.

This supplement checks positions, multiplicities and path membership.
For all sign justifications and leaf balances use treecheck.py and audit.py.
"""
import limit
from collections import Counter
from itertools import combinations, product
from math import comb, prod
from pathlib import Path
import json
import sys

ROOT = Path(__file__).resolve().parents[1]
LABELS = [(i,) for i in range(5)] + list(combinations(range(5), 2))


def encode(rows):
    return ''.join('\t'.join(map(str, r)) + '\n' for r in rows).encode('ascii')


def short(key):
    return json.dumps(key, separators=(',', ':'))


def domains(profile, word, vectors):
    """List the rank domains directly from the contrasts in certificate order."""
    n = len(word)
    domains = [(5*k,) for k in range(n)]
    opening = list(range(n))
    for vector in vectors:
        sums = [sum(vector[j] for j in s) for s in LABELS]
        visible = []
        for k, ch in enumerate(word):
            v = sums[ord(ch.upper())-65]
            if v:
                visible.append((k, v if ch.isupper() else -v))
        degree = 9 - sum(int(m) for m, v in zip(profile, sums) if v == 0)
        last, value = visible[-1]
        last -= n
        value *= -1  # Odd total degree, preceding half-turn.
        for k, v in visible:
            if v * value * (-1)**(k-last-1) < 0:
                opening.append(last % n)
                domains.append(tuple(x % (5*n) for x in range(5*last+1, 5*k)))
                degree -= 1
            last, value = k, v
        assert degree == 0
    return domains, opening


def compressed(points):
    """Keep all marked positions. Rank occupied slots consecutively per gap."""
    out = []
    for x in points:
        base = x - x % 5
        out.append(base + len({y for y in points if base < y <= x}))
    return tuple(out)


def multiplicity(points):
    # For r occupied ranks in one gap, choose r of its four slots in order.
    counts = Counter(x//5 for x in set(points) if x % 5)
    return prod(comb(4, r) for r in counts.values())


def count_positions(record, quads):
    _, profile, word, _, vectors, comparisons, _, _ = record
    ranks, starts = domains(profile, word, vectors)
    modulus = 5*len(word)
    raw = passed = orders = sides = 0
    for ids in sorted(quads):
        assert len(set(ids)) == 4
        checks = [(ids.index(i), ids.index(j), 5*starts[i]) for i, j, *_ in comparisons
                  if i in ids and j in ids]
        dense = Counter()
        for points in product(*(ranks[k] for k in ids)):
            raw += 1
            if any((points[i]-cut) % modulus >= (points[j]-cut) % modulus
                   for i, j, cut in checks):
                continue
            a, b, c, d = points
            assert 0 < (b-a) % modulus < (c-a) % modulus < (d-a) % modulus
            passed += 1
            dense[compressed(points)] += 1
        assert dense
        orders += len(dense)
        for key, copies in dense.items():
            assert copies == multiplicity(key)
            a, b, c, d = key
            # Representatives (1,x) test the two summands in the determinant
            # identity. Only the strictly cyclic sign pattern is used.
            diag = abs((c-a)*(d-b))
            first, second = abs((b-a)*(d-c)), abs((d-a)*(c-b))
            for x, y in ((first, second), (second, first)):
                assert 0 < x < diag and diag-x == y
                sides += 1
    assert sides == 2*orders
    return raw, raw-passed, passed, orders, sides


def trace(record, ranges):
    number, _, word, _, _, _, keys, root = record
    quads = set()
    leaves = 0
    kinds = Counter()

    def collect(a):
        if a[0] != 'der':
            quads.add(tuple(a[:4]))

    for k in keys:
        if k[0] == 't':
            collect(k[1])
            collect(k[2])
        elif k[0] == 'split' and k[1][0] == 'p':
            collect(k[1][1])

    def visit(node, path, active):
        nonlocal leaves
        if node[0] != 'branch':
            for i, multiplier in node:
                if keys[i][0] == 'split':
                    assert multiplier > 0 and short(keys[i][1]) in active
            leaves += 1
            return
        _, (a, b), left, right = node
        if a[0] == 'p':
            assert b[0] == 'p'
            u, v = a[1], b[1]
            if u[0] == 'der':
                kind = 'derivative'
                assert u[:5] == v[:5] and {u[4], u[5], v[5]} == {0, 1, 2}
                assert u[6] == v[6] == -1
            else:
                kind = 'four-point'
                assert u[:4] == v[:4] and u[4:] == [1, 0] and v[4:] == [0, 1]
                collect(u)
        else:
            kind = 'triangle'
            s, t, j, k, exp = a
            assert s in 'FHIJLNO' and s not in word.upper() and exp == 2
            assert len({t, j, k}) == 3 and b == [s, t, k, j, 2]
        kinds[kind] += 1
        loc = len(ranges)
        ranges.append(None)
        first = leaves+1
        visit(left, path+'L', active | {short(a)})
        middle = leaves
        visit(right, path+'R', active | {short(b)})
        assert first <= middle < leaves
        ranges[loc] = (number, path or '.', kind, first, middle, middle+1, leaves,
                       short(a), short(b))

    visit(root, '', set())
    assert sum(kinds.values()) == leaves-1
    return (number, word, leaves, len(quads), *count_positions(record, quads)), kinds


def compute():
    ranges = [('row','path','rule','left_first','left_last','right_first','right_last',
               'left_premise','right_premise')]
    counts = [('row','word','leaves','quadruples','before_filters','filtered_out',
               'placements','compressed','side_checks')]
    by_rule = Counter()
    for path in sorted((ROOT/'data').glob('tree_*.json')):
        row, kinds = trace(json.loads(path.read_text(encoding='ascii')), ranges)
        counts.append(row)
        by_rule.update(kinds)
        print(*row)
    totals = [sum(col) for col in list(zip(*counts[1:]))[2:]]
    assert totals == [583, 7514, 253606, 23965, 229641, 26076, 52152]
    assert by_rule == {'four-point':462, 'derivative':19, 'triangle':95}
    assert len(ranges) == 577 and len(counts) == 8
    print('Total', *totals)
    print('576 branches mapped to contiguous left and right leaf ranges.')
    return {'branch_ranges.tsv':encode(ranges), 'placements.tsv':encode(counts)}


if __name__ == '__main__':
    if len(sys.argv) == 1:
        for name, data in compute().items():
            assert (ROOT/'results'/name).read_bytes() == data, name
        print('Both trace tables match byte for byte.')
    elif len(sys.argv) == 3 and sys.argv[1] == '--export':
        out = Path(sys.argv[2])
        tables = compute()
        out.mkdir()
        for name, data in tables.items():
            (out/name).write_bytes(data)
    else:
        raise SystemExit('Usage: python3 -B code/tree_paths.py [--export NEW_DIRECTORY]')
