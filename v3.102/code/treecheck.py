"""Verify a binary tree of exact exponent balances using the v3.101 chart.

Every inner node covers two alternatives, including equality. Each leaf uses
only its own path, with signed weights on equations and positive weights on
all inequalities. The surviving exponent of 2 must be strictly negative.
An optimizer is not needed. Run with ordinary Python, with assertions on.
"""
import limit
import json
import sys
from collections import Counter
from functools import lru_cache
from pathlib import Path

import residual as old


def code(key):
    return json.dumps(key, separators=(',', ':'))


def add(dst, row, factor):
    for key, value in row.items():
        dst[key] += factor * value


@lru_cache(maxsize=1024)
def power_bound(i, j, m):
    # With 0**0 defined as 1, i=0 or j=0 covers a single ratio.
    return (i+j)**(i+j) >= (1 << m) * i**i * j**j


def verify(rows, rec):
    """Verify one complete orbit and return its members and proof counts."""
    number, profile, word, members, V, C, keys, tree = rec
    assert type(number) is int and 1 <= number <= len(rows)
    assert list(rows[number-1]) == [profile, word]
    orbit = old.orbit(profile, word)
    assert old.ints(members)
    assert members == [j for j, (p, w) in enumerate(rows, 1) if p == profile and w in orbit]
    assert len(members) == len(orbit)
    chart = old.Chart(profile, word, V)
    for args in C:
        chart.compare(*args)
    assert len(chart.pairs) == len(C)
    stats = Counter()

    def pair(a, b):
        # Both ratios have the same numerator and complementary summands.
        if a[0] == 'der':
            assert a[:5] == b[:5] and a[-1] == b[-1] == -1
            assert {a[4], a[5], b[5]} == {0, 1, 2}
        else:
            assert a[:4] == b[:4] and a[4:] == [1, 0] and b[4:] == [0, 1]
        return chart.inequality(a)[0], chart.inequality(b)[0]

    def cut(key):
        if key[0] == 'p':
            # The selected summand is at least half the whole.
            _, a = key
            r, strict = chart.inequality(a)
            assert strict
            t = Counter(one=1)
            t.subtract(r)
            return t
        # The selected length is at least half the target length.
        s, t, j, k, b = key
        assert len(s) == 1 and s in 'FHIJLNO' and s not in chart.w
        assert b == 2 and old.ints(key[1:]) and len({t, j, k}) == 3
        assert 0 <= min(t, j, k) and max(t, j, k) < len(word)
        return old.challenge(*key)

    def row(key):
        if key[0] in ('m', 'r', 'h'):
            return chart.equation(key), True
        if key[0] == 'split':
            _, premise = key
            return cut(premise), False
        if key[0] in ('pl', 'pu'):
            # Optional rational enclosure of log2(3).
            kind, p, m = key
            assert old.ints([p, m]) and p == 3 and m in (405, 406)
            d = 1 if kind == 'pl' else -1
            assert d * (3**256 - 2**m) > 0
            return Counter({('prime', 3): 256*d, 'one': -m*d}), False
        typ, a, b, i, j, m = key
        assert typ == 't' and old.ints([i, j, m])
        assert 0 <= i <= 16384 and 0 <= j <= 16384 and i+j > 0 and 0 <= m <= 32768
        assert power_bound(i, j, m)
        u, v = pair(a, b)
        r = Counter(one=-m)
        add(r, u, i)
        add(r, v, j)
        return r, False

    table = [row(key) for key in keys]
    assert len(set(map(code, keys))) == len(keys)
    used = set()

    def visit(node, path, depth):
        stats['depth'] = max(stats['depth'], depth)
        if node[0] == 'branch':
            _, (a, b), left, right = node
            if a[0] == 'p':
                assert b[0] == 'p' and len(a) == len(b) == 2
                pair(a[1], b[1])
                stats['derivative' if a[1][0] == 'der' else 'four-point'] += 1
            else:
                s, t, j, k, m = a
                assert b == [s, t, k, j, m]
                stats['triangle'] += 1
            for premise, child in ((a, left), (b, right)):
                cut(premise)
                visit(child, path | {code(premise)}, depth+1)
            return
        total = Counter()
        for idx, weight in node:
            assert old.ints([idx, weight]) and 0 <= idx < len(keys)
            r, equality = table[idx]
            assert weight and (weight > 0 or equality)
            if keys[idx][0] == 'split':
                assert code(keys[idx][1]) in path
            add(total, r, weight)
            used.add(idx)
        assert total.pop('one', 0) < 0 and not any(total.values())
        stats['leaves'] += 1
        stats['terms'] += len(node)

    visit(tree, set(), 0)
    assert len(used) == len(keys)
    assert stats['four-point'] + stats['derivative'] + stats['triangle'] == stats['leaves']-1
    return members, len(V), len(chart.arcs)-len(word), len(C), len(keys), dict(sorted(stats.items()))


def files(args):
    if args:
        if len(args) < 2:
            raise SystemExit('Usage: python3 -B code/treecheck.py [INPUT TREE ...]')
        return Path(args[0]), list(map(Path, args[1:]))
    base = Path(__file__).resolve().parents[1] / 'data'
    return base / 'survivors.txt', sorted(base.glob('tree_*.json'))


if __name__ == '__main__':
    inp, proofs = files(sys.argv[1:])
    rows = [s.split() for s in inp.read_text(encoding='ascii').splitlines()]
    assert proofs
    covered = set()
    for proof in proofs:
        record = json.loads(proof.read_text(encoding='ascii'))
        result = verify(rows, record)
        print(record[0], record[2], *result)
        assert covered.isdisjoint(result[0])
        covered.update(result[0])
    print('Excluded input rows:', *sorted(covered))
