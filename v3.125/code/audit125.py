"""Reconstruct every certificate directly from the words and sparse weights.

The sole local import enforces the process limit. No row, branch or
reflection code is imported from the other verifier.
"""
import limit
from collections import Counter, defaultdict
from functools import lru_cache
from hashlib import sha256
from itertools import combinations, product
from math import gcd
from pathlib import Path
import json


DATA = Path(__file__).resolve().parents[1] / 'data'
QUADRATIC = 'FHIJLNO'
BLOCKS = dict(zip('ABFGHIJKLMNO', '1 2 12 13 14 15 23 24 25 34 35 45'.split()))
CONTRASTS = []
for v in product(range(-2, 3), repeat=5):
    if sum(v) or gcd(*v) != 1 or next(x for x in v if x) < 0:
        continue
    CONTRASTS.append({a: sum(v[int(j)-1] for j in b) for a, b in BLOCKS.items()})
assert len(CONTRASTS) == 165
assert 2**485 > 3**306 and 3**665 > 2**1054


def lin(*items):
    """Accept rows and (integer, row) pairs. Omit zero coordinates."""
    out = defaultdict(int)
    for item in items:
        m, row = item if type(item) is tuple else (1, item)
        for k, a in row.items():
            out[k] += m * a
    return {k: a for k, a in out.items() if a}


def lg(n):
    assert n > 0
    factors = Counter()
    for p in (2, 3):
        while n % p == 0:
            factors[str(p)] += 1
            n //= p
    assert n == 1
    return dict(factors)


def distance(i, j):
    # A real-real column is a single logarithm. A mixed column is twice a
    # logarithm. A hidden-hidden column is the log of a product of distances.
    assert i != j
    return {frozenset((i, j)): 1}


def evaluations(word, doubles, missing):
    """Build log evaluations after division and locate the forced gaps."""
    n = len(word)
    mult = [1 + (c.upper() in doubles) for c in word]
    for f in CONTRASTS:
        hidden = [a for a in missing if not f[a]]
        seen = [i for i in range(n) if f[word[i].upper()]]
        gone = [i for i in range(n) if i not in seen]
        deg = 9 - sum(mult[i] for i in gone) - 2 * len(hidden)
        assert seen and deg >= 0

        # Compute the sign after dividing out each invisible real factor.
        signs = {}
        for i in seen:
            parity = word[i].islower() + sum(mult[k] for k in gone if k < i)
            signs[i] = (-1)**parity * f[word[i].upper()]
        gaps = [(i, j) for i, j in zip(seen, seen[1:] + seen[:1])
                if signs[i]*signs[j]*(-1)**(deg*(j <= i)) < 0]
        assert len(gaps) <= deg and (deg - len(gaps)) % 2 == 0
        if len(gaps) < deg:
            continue

        # For real points store the ordinary log evaluation. The additional
        # table U uses twice the logarithm at both real and hidden points.
        real = {}
        for i in seen:
            real[i] = lin({i: 1}, lg(abs(signs[i])),
                          *((-mult[j], distance(i, j)) for j in gone),
                          *((-1, distance(i, a)) for a in hidden))
        U = {}
        if deg <= 1:
            U = {i: lin((2, real[i])) for i in seen}
            for z in missing:
                if f[z]:
                    U[z] = lin({z: 2}, (2, lg(abs(f[z]))),
                               *((-mult[j], distance(z, j)) for j in gone),
                               *((-2, distance(z, a)) for a in hidden))
        yield real, gaps, U


def pair_rows(n, tests):
    strict, equal = {}, {}
    for a, b in combinations(range(n), 2):
        def ratio(i):
            return lin(distance(i, a), (-1, distance(i, b)))

        def push(row):
            strict[frozenset(row.items())] = row

        for j in (2, 3, 4):
            push(lin(lg(j), (-1, lg(j-1))))
        for arc in (list(range(a+1, b)),
                    list(range(a-1, -1, -1)) + list(range(n-1, b, -1))):
            for i, j in zip(arc, arc[1:]):
                push(lin(ratio(j), (-1, ratio(i))))
        for real, gaps, _ in tests:
            if a not in real or b not in real:
                continue
            delta = lin(real[a], (-1, real[b]))
            if not gaps:
                row = lin((-1, delta))
                equal[frozenset(row.items())] = row
            else:
                ends = [(i, j) if a <= i < b else (j, i) for i, j in gaps]
                if all(lo != a for lo, hi in ends):
                    push(lin(delta, *((-1, ratio(lo)) for lo, hi in ends)))
                if all(hi != b for lo, hi in ends):
                    push(lin((-1, delta), *(ratio(hi) for lo, hi in ends)))
    return list(strict.values()), list(equal.values())


def reconstruct(word, doubles):
    n = len(word)
    missing = sorted(set(QUADRATIC) - set(word.upper()))
    assert len(set(doubles)) == len(doubles) == 2
    assert set(doubles) <= set(QUADRATIC)
    assert Counter(word.upper() + doubles + 2*''.join(missing)) == Counter('ABGKM' + QUADRATIC*2)
    tests = list(evaluations(word, doubles, missing))
    S, E = pair_rows(n, tests)
    W, T = [], []
    for i, j, k, l in combinations(range(n), 4):
        T.append(('real', lin(distance(i, k), distance(j, l)),
                  lin(distance(i, j), distance(k, l)), lin(distance(i, l), distance(j, k))))
    for real, gaps, _ in tests:
        if len(gaps) != 1:
            continue
        start = gaps[0][1]
        order = [(start+j) % n for j in range(n) if (start+j) % n in real]
        assert len(order) >= 3
        for i, j, k in combinations(order, 3):
            T.append(('linear', lin(real[j], distance(i, k)),
                      lin(real[i], distance(j, k)), lin(real[k], distance(i, j))))
    for _, X, Y, Z in T:
        S.extend([lin(X, (-1, Y)), lin(X, (-1, Z))])
        for a, b in [(1, 1), (1, 2), (2, 1), (1, 3), (3, 1)]:
            W.append(lin((a+b, X), (-a, Y), (-b, Z), (-a-b, lg(a+b)), (a, lg(a)), (b, lg(b))))
    S.extend([{'2': 485, '3': -306}, {'3': 665, '2': -1054}])

    def orientations(kind, g):
        # Each of the three terms may be bounded by the other two.
        for k in range(3):
            T.append((kind, g[k], *(g[:k] + g[k+1:])))

    for z in missing:
        for triple in combinations(range(n), 3):
            orientations('nonreal', [
                lin(distance(z, i), (2, distance(*(j for j in triple if j != i))))
                for i in triple])
    for real, gaps, U in tests:
        if not gaps:
            first, *rest = U.values()
            E.extend(lin(first, (-1, entry)) for entry in rest)
        if len(gaps) == 1:
            for z in missing:
                if z not in U:
                    continue
                for i, j in combinations(real, 2):
                    orientations('mixed', [lin(U[z], (2, distance(i, j))),
                                           lin(U[i], distance(z, j)), lin(U[j], distance(z, i))])
    return S, E, W, T


@lru_cache(maxsize=8192)
def exponent(total, weight):
    # Find the first power reaching the target by repeated doubling.
    target, x, p = total**256, weight**256, 0
    while x < target:
        x *= 2
        p += 1
    assert x // 2 < target <= x
    return p


def verify(word, doubles, tree):
    S, E, W, triangles = reconstruct(word, doubles)
    rows = S + E + W
    stats = Counter()

    def walk(node):
        assert type(node) is list and len(node) in (1, 3)
        if len(node) == 1:
            assert type(node[0]) is list and node[0]
            total, last = defaultdict(int), -1
            for j, weight in node[0]:
                assert type(j) is int and type(weight) is int
                assert last < j < len(rows) and weight != 0
                assert weight > 0 or len(S) <= j < len(S)+len(E)
                for key, value in rows[j].items():
                    total[key] += weight * value
                last = j
                stats['weights'] += 1
            assert node[0][0][0] < len(S) and not any(total.values())
            stats['leaves'] += 1
            return

        test, left, right = node
        assert type(test) is list and len(test) == 3
        j, a, b = test
        assert all(type(x) is int for x in test)
        assert 0 <= j < len(triangles) and min(a, b) > 0
        kind, X, Y, Z = triangles[j]
        scale = 2 if kind in ('nonreal', 'mixed') else 1
        stats[kind] += 1
        for side, weight, child in [(Y, a, left), (Z, b, right)]:
            rows.append(lin((256, side), (-256, X), {'2': scale*exponent(a+b, weight)}))
            walk(child)
            rows.pop()

    walk(tree)
    assert stats['leaves'] == 1 + sum(stats[k] for k in ('real', 'linear', 'nonreal', 'mixed'))
    return stats


def stream_trees(path):
    # The archive writes one complete order and its tree per line.
    with path.open('rb') as f:
        assert f.readline() == b'[\n'
        line = f.readline()
        while line.endswith(b',\n'):
            yield json.loads(line[:-2])
            line = f.readline()
        yield json.loads(line)
        assert f.read() == b']\n'


def run():
    source = (DATA / 'remaining124.json').read_bytes()
    assert sha256(source).hexdigest() == '123a97d87aca9449758342595816c51ff65148633a60fde8b68e5650f146be51'
    words = json.loads(source)
    records = stream_trees(DATA / 'trees125.json')
    assert len(words) == 38
    done, counts = set(), Counter()
    for i, tree in records:
        assert type(i) is int and 0 <= i < len(words) and i not in done
        done.add(i)
        counts.update(verify(*words[i][1:], tree))
    assert len(done) == 18 and counts['leaves'] == 101008 and counts['weights'] == 6420785
    print('Separate reconstruction:', len(done), 'trees,', counts['leaves'], 'leaves,',
          counts['weights'], 'nonzero multipliers.')
    print('Nodes by type:', [(k, counts[k]) for k in ('real', 'linear', 'nonreal', 'mixed')])


if __name__ == '__main__':
    run()
