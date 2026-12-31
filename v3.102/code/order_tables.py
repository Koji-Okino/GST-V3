"""Replay both integer verifiers and regenerate all six signed-order tables."""
import limit
from collections import Counter
from hashlib import sha256
from itertools import combinations, permutations
from pathlib import Path
import sys
import json
import residual
import second
import treecheck
import audit

ROOT = Path(__file__).resolve().parents[1]
HASHES = {
    'candidates.txt': '874488dc7e52729b353513129795ca140326c392a36ff6554140a29db60659c1',
    'survivors.txt': '0e4443bfbdf5b432c1930191ddef9bfe5fe165b47fb5f28c0a8855479911249c',
}
PROFILE = '110002122212122'
ABC = 'ABCDEFGHIJKLMNO'
DEG = dict(zip(ABC, map(int, PROFILE)))
SPLITS = [(i,) for i in range(1, 6)] + list(combinations(range(1, 6), 2))
INPUT_CHARTS = [
    ('AGKB', '+', '+', 50), ('BAGK', '+', '-', 10),
    ('GKBA', '-', '+', 10), ('ABGK', '+', '-', 2),
    ('BGKA', '-', '-', 2), ('GKAB', '-', '+', 2),
]


def encode(rows, sep='\t'):
    return ''.join(sep.join(map(str, row))+'\n' for row in rows).encode('ascii')


def inputs():
    raw = {name: (ROOT/'data'/name).read_bytes() for name in HASHES}
    for name, data in raw.items():
        assert sha256(data).hexdigest() == HASHES[name], name
    assert sum(DEG.values()) == 19
    residual = ''.join(str(9 - sum(DEG[c] for c, S in zip(ABC, SPLITS)
                                   if (i in S) == (j in S))) for i, j in SPLITS[5:])
    assert residual == '2202022000'
    words = []
    for line in raw['survivors.txt'].decode('ascii').splitlines():
        profile, word = line.split()
        assert profile == PROFILE and word.startswith('A') and set(word.upper()) <= set(ABC)
        assert all(DEG[c] - word.upper().count(c) in (0, 2) for c in ABC)
        words.append(word)
    assert len(words) == len(set(words)) == 76
    tables = {
        'survivors.txt': encode(((PROFILE, w) for w in words), ' '),
        'candidates.txt': encode([(PROFILE, residual, len(words))], ' '),
    }
    assert tables == raw
    print('Both v3.101 input digests verified. Profile', PROFILE, 'residual degrees', residual)
    return words


def relabellings():
    # Test all permutations of the five labels against the split degrees.
    rules = {}
    for p in permutations(range(1, 6)):
        target = ''.join(ABC[SPLITS.index(tuple(sorted(p[j-1] for j in S)))] for S in SPLITS)
        if all(DEG[x] == DEG[y] for x, y in zip(ABC, target)):
            rules[p] = str.maketrans(ABC+ABC.lower(), target+target.lower())
    assert set(rules) == {(1, 2, 3, 4, 5), (2, 1, 4, 3, 5)}
    return list(rules.values())


def orbits(words):
    rules = relabellings()
    lookup = {w: i for i, w in enumerate(words, 1)}
    groups = {}
    for i, word in enumerate(words, 1):
        images = set()
        for rule in rules:
            # Signs reverse on the next half-turn. Read in both directions
            # from the unique positive A in the doubled signed word.
            half = word.translate(rule)
            full = half + half.swapcase()
            assert full.count('A') == 1
            anchor = full.index('A')
            for step in (-1, 1):
                images.add(''.join(full[(anchor+step*j) % len(full)] for j in range(len(half))))
        assert images == residual.orbit(PROFILE, word) == second.images(PROFILE, word)
        members = sorted(lookup[w] for w in images)
        assert i in members and groups.setdefault(members[0], members) == members
    assert sorted(i for group in groups.values() for i in group) == list(range(1, len(words)+1))
    assert set(map(len, groups.values())) <= {2, 4}
    print(len(words), 'orders in', len(groups), 'classes.')
    result = [('representative', 'profile', 'word', 'size', 'rows')]
    for i, members in sorted(groups.items()):
        result.append((i, PROFILE, words[i-1], len(members), ','.join(map(str, members))))
    return encode(result)


def signs(words):
    marks = 'AGKB'
    quadratics = 'FHIJLNO'
    detail = [('row', 'word', 'chart', 'order', 'C_G', 'C_K',
               *(f'{c}_{m}' for m in marks for c in quadratics))]
    counts = Counter()
    for i, word in enumerate(words, 1):
        left, right = word.upper().split('M')
        chart = right + left
        if chart.index('G') > chart.index('K'):
            chart = chart[::-1]
        order = ''.join(c for c in chart if c in marks)
        sign = {}
        for m in marks:
            head, tail = chart.split(m)
            for c in quadratics:
                # An odd number of real marks to the right makes the
                # monic quadratic negative. Double roots do not change sign.
                assert head.count(c) % 2 == tail.count(c) % 2
                sign[c, m] = '-' if tail.count(c) % 2 else '+'
            assert all(sign[c, m] == '+' for c in 'FHJNO')
        assert all(sign[c, 'G'] == sign[c, 'K'] for c in 'IL')
        if order == 'AGKB':
            assert set(sign.values()) == {'+'}
        if order == 'BGKA':
            assert sign['I','G'] == sign['L','G'] == '-'
            assert all(sign['I',m] != sign['L',m] for m in 'AB')
        # All other factors in the two ratios are positive at these marks.
        cg, ck = sign['L', 'G'], sign['I', 'K']
        counts[order, cg, ck] += 1
        detail.append((i, word, chart, order, cg, ck,
                       *(sign[c, m] for m in marks for c in quadratics)))
    assert set(counts) <= {(o, g, k) for o, g, k, n in INPUT_CHARTS}
    if len(words) == 76:
        assert counts == {(o, g, k): n for o, g, k, n in INPUT_CHARTS}
    print('Endpoint signs verified:', 28*len(words))
    print('Signs of C_G and C_K from L(0) and I(1).')
    summary = [('order', 'C_G', 'C_K', 'count')]
    for order, g, k, _ in INPUT_CHARTS:
        row = (order, g, k, counts[order, g, k])
        summary.append(row)
        print(*row)
    return encode(detail), encode(summary)



def compute():
    words = inputs()
    assert len(orbits(words).splitlines()) == 22
    signs(words)
    rows = [(PROFILE, w) for w in words]
    certificates = sorted((ROOT/'data').glob('tree_*.json'))
    assert [path.name for path in certificates] == [
        f"tree_{i:02d}.json" for i in (1, 6, 12, 13, 14, 18, 21)]
    covered = set()
    fields = ['depth', 'four-point', 'derivative', 'triangle', 'leaves', 'terms']
    heading = ('row', 'word', 'members', 'contrasts', 'roots', 'comparisons', 'keys',
               *fields, 'quadruples', 'placements')
    trees = [heading]
    totals = Counter()
    for path in certificates:
        record = json.loads(path.read_text(encoding='ascii'))
        i, _, w = record[:3]
        assert path.name == f'tree_{i:02d}.json'
        first = treecheck.verify(rows, record)
        second_result = audit.verify(rows, record)
        assert first == second_result[:-1]
        ids, nv, nr, nc, nk, stats = first
        detail = second_result[-1]
        assert i == ids[0] and covered.isdisjoint(ids)
        covered.update(ids)
        tree = (i, w, ','.join(map(str, ids)), nv, nr, nc, nk,
                *(stats.get(k, 0) for k in fields), detail['quadruples'], detail['placements'])
        trees.append(tree)
        print(*tree)
        totals.update(stats)
        totals.update(detail)
        totals['keys'] += nk
    assert len(covered) == 28
    assert [totals[k] for k in ('four-point', 'derivative', 'triangle')] == [462, 19, 95]
    assert [totals[k] for k in ('leaves', 'terms')] == [583, 150074]
    assert [totals[k] for k in ('quadruples', 'placements')] == [7514, 229641]
    print('Two exact checks per tree. Input rows excluded:', *sorted(covered))
    print('Trees:', len(certificates), 'Maximum depth:', max(t[7] for t in trees[1:]))
    for k in ['keys', *fields[1:], 'quadruples', 'placements']:
        print(k, totals[k])
    remain = [w for i, w in enumerate(words, 1) if i not in covered]
    groups = orbits(remain)
    assert len(groups.splitlines()) == 22-len(certificates)
    endpoints, charts = signs(remain)
    assert [int(r.split()[-1]) for r in charts.splitlines()[1:]] == [34, 4, 4, 2, 2, 2]
    return {
        'trees.tsv': encode(trees),
        'survivors.txt': encode(((PROFILE, w) for w in remain), ' '),
        'candidates.txt': encode([(PROFILE, '2202022000', len(remain))], ' '),
        'orbits.tsv': groups,
        'endpoints.tsv': endpoints,
        'charts.tsv': charts,
    }


if __name__ == '__main__':
    if len(sys.argv) == 1:
        for name, data in compute().items():
            assert (ROOT/'results'/name).read_bytes() == data, name
        print('All six tables match byte for byte.')
    elif len(sys.argv) == 3 and sys.argv[1] == '--export':
        folder = Path(sys.argv[2])
        tables = compute()
        folder.mkdir()
        for name, data in tables.items():
            (folder/name).write_bytes(data)
        print('Six new tables written.')
    else:
        raise SystemExit('Usage: python3 -B code/order_tables.py [--export NEW_DIRECTORY]')
