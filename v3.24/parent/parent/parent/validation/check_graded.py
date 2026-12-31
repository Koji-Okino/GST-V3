"""Deterministic tests of the graded formula at 2,880 distinct endpoint pairs.

Use the cell-inclusion paths and explicit substitutions of audit.py as the
reference calculation. Only calls to the program under test use transform.py.
The data files of v3.21 need not supply any distances or test answers.
"""
from functools import cache
from hashlib import sha256
from itertools import product
from pathlib import Path
import json
import sys
import audit as ref

if not __debug__:
    raise RuntimeError("Enable assertions")
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / 'code'))
import transform as tested

ORDER = (367, 385, 477, 454, 424, 403)
RADICES = [len(x) for x in ref.variants]
VARIABLE = [i for i, r in enumerate(RADICES) if r > 1]
GRADED = {e for e, ps in ref.paths.items() if len({len(p) for p in ps}) == 1}


def active(e):
    a, b = e
    return tuple(i for i in VARIABLE
                 if ref.v[ref.book[i]['upper']] <= ref.v[a]
                 and ref.v[b] <= ref.v[ref.book[i]['lower']])


def draw(*key):
    # Deterministic integer independent of Python's hash seed or RNG version.
    return int.from_bytes(sha256(str(key).encode('ascii')).digest()[:16], 'big')


def index(digits):
    n = 0
    for i, base in enumerate(RADICES):
        n = n * base + digits.get(i, 0)
    return n


@cache
def extremes(e, choices):
    """All-source distances in a graph of explicit path substitutions."""
    ps = ref.paths[e]
    if len(ps) == 1:
        return 0, ps[0], ps[0]
    rules = ref.rule_map(dict(choices))
    graph = {p: list(ref.neighbours(p, rules)) for p in ps}
    d = -1
    for p in ps:
        queue = [p]
        dist = {p: 0}
        for q in queue:
            for u in graph[q]:
                if u not in dist:
                    dist[u] = dist[q] + 1
                    queue.append(u)
        assert len(dist) == len(ps)
        if dist[queue[-1]] > d:
            d, left, right = dist[queue[-1]], p, queue[-1]
    return d, left, right


def main():
    rows = {e: active(e) for e in sorted(GRADED)}
    special = [e for e, bits in rows.items() if bits]
    assert len(GRADED) == 5640 and len(special) == 15
    assert set().union(*(set(rows[e]) for e in special)) == set(ORDER)
    seen = set()
    digest = sha256()
    improved = 0
    for part, box in enumerate(tested.BOXES):
        pools = [[e for e in rows if e[0] in row] for row in box]
        assert set(special) <= set(pools[7])
        for j, chosen in enumerate(special):
            for z, bits in enumerate(product((0, 1), repeat=6)):
                key = (part, j, z)
                digits = {i: draw(0, *key, i) % RADICES[i] for i in VARIABLE}
                digits.update(zip(ORDER, bits))
                n = index(digits)
                assert tested.decode(n) == digits
                es = [pool[draw(1, *key, i) % len(pool)] for i, pool in enumerate(pools)]
                es[7] = chosen
                assert all(not rows[e] for i, e in enumerate(es) if i != 7)
                start, end = map(sorted, zip(*es))
                identity = tuple(start), tuple(end)
                assert identity not in seen
                seen.add(identity)
                obj = dict(start=start[::-1], end=end)
                left, right = [], []
                h, local, swaps = 0, 0, 0
                for e in es:
                    d, p, q = extremes(e, tuple((i, digits[i]) for i in rows[e]))
                    k = len(p) - 1
                    assert len(q) == k + 1
                    left.extend(zip(p, p[1:]))
                    right[0:0] = list(zip(q, q[1:]))
                    swaps += h * k
                    h += k
                    local += d
                expected = dict(system=n, length=h, exchanges=swaps, local=local,
                                diameter=swaps+local)
                assert tested.fixed_ends(obj, n) == expected
                r = tested.transform(dict(obj, steps=left),
                                     dict(start=start, end=end[::-1], steps=right), n)
                assert r['optimal'] and r['upper'] == r['lower'] == swaps + local
                assert r['swaps'] == swaps and r['bridges'] == local
                diff = tested.fixed_ends(obj, 0)['diameter'] - r['upper']
                assert diff == int(len({digits[i] for i in rows[chosen]}) > 1)
                improved += diff
                record = [part, chosen, z, n, start, end, h, swaps, local, diff]
                digest.update((json.dumps(record, separators=(',', ':')) + '\n').encode())
        print('PASS upper class', part, '15 intervals x 64 words = 960 cases')
    assert len(seen) == 2880 and improved == 3 * (5*32 + 3*48 + 56)
    print('PASS 2880 distinct graded endpoint pairs, formula and realizing transformations')
    print('Improved over the standard catalogue in this sample:', improved)
    print('SHA-256 of ordered test records:', digest.hexdigest())


if __name__ == '__main__':
    main()
