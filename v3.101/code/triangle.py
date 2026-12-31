"""Verify two triangle certificates and remove the orbit of AGkbHHllM."""
import limit
from collections import Counter
from hashlib import sha256
from itertools import combinations, permutations
from pathlib import Path
import sys
import json
import residual
import second

ROOT = Path(__file__).resolve().parents[1]
HASHES = {
    'candidates.txt': '044013a40aba5fbae39cf56acb1fb0b1d4a22def23ff5b2949254f621506860f',
    'survivors.txt': '833aef93c1a2eafd17df16ecccb504f7a67b0037baa7ec84c671684d385a3286',
}
PROFILE = '110002122212122'
ABC = 'ABCDEFGHIJKLMNO'
DEG = dict(zip(ABC, map(int, PROFILE)))
SPLITS = [(i,) for i in range(1, 6)] + list(combinations(range(1, 6), 2))
EXPECTED = [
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
    assert len(words) == len(set(words)) == 80
    tables = {
        'survivors.txt': encode(((PROFILE, w) for w in words), ' '),
        'candidates.txt': encode([(PROFILE, residual, len(words))], ' '),
    }
    assert tables == raw
    print('Both v3.100 input digests verified. Profile', PROFILE, 'residual degrees', residual)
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
    assert Counter(map(len, groups.values())) == {4: (len(words)-8)//4, 2: 4}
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
    assert counts == {(o, g, k): n for o, g, k, n in EXPECTED}
    print('F, H, J, N and O are positive at A, G, K and B in all 76 remaining orders.')
    print('Signs of C_G and C_K from L(0) and I(1).')
    summary = [('order', 'C_G', 'C_K', 'count')]
    for order, g, k, _ in EXPECTED:
        row = (order, g, k, counts[order, g, k])
        summary.append(row)
        print(*row)
    return encode(detail), encode(summary)


def compute():
    before = inputs()
    assert len(orbits(before).splitlines()) == 23
    rows = [(PROFILE,w) for w in before]
    records = [json.loads(s) for s in (ROOT/'data'/'residual.jsonl').read_text(encoding='ascii').splitlines()]
    assert len(records)==2 and records[0][:5]==records[1][:5]
    assert records[0][:4]==[1,PROFILE,'AGkbHHllM',[1,6,33,75]]
    assert [r[-1] for r in records]==[['F',3,2,5,2,9788913054],['F',3,5,2,2,195474]]
    covered, first = residual.verify(rows, records)
    again, stats = second.verify(rows, records)
    assert again == covered == [1,6,33,75] and first == [r[:-1] for r in stats]
    assert [r[4:] for r in stats] == [(16,17,83,29,23,106,1,78,29,9,12224),
                                       (16,17,72,16,15,89,1,67,23,6,5314)]
    print('Each of two exact verifiers confirms both integer certificates.')
    print('Input rows excluded:', *covered)
    print('The two strict bounds contradict the triangle inequality for F at positions 3, 2, 5.')
    names='row word factor t j k bound multiplier contrasts roots marks residuals unmarked quadruples derivatives strict weak comparisons configurations'.split()
    certs=[names]
    for r,st in zip(records,stats):
        certs.append((*st[:2],*r[-1],*st[4:]))
        print(*certs[-1])
    words=[w for i,w in enumerate(before,1) if i not in covered]
    assert len(words)==76
    tables = {
        'triangle.tsv': encode(certs),
        'survivors.txt': encode(((PROFILE,w) for w in words),' '),
        'candidates.txt': encode([(PROFILE,'2202022000',len(words))],' '),
    }
    tables['orbits.tsv'] = orbits(words)
    tables['endpoints.tsv'], tables['charts.tsv'] = signs(words)
    return tables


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
        raise SystemExit('Usage: python3 -B code/triangle.py [--export NEW_DIRECTORY]')
