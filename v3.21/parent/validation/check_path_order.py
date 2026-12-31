"""Compare Section 9 with explicit sorting, and test the cuts between upper classes.

The paths come from set inclusion. The routines under test are the distributed
selector and ranker. The 65-coordinate embeddings use the supplied source rows.
"""
from collections import defaultdict
from itertools import product
from pathlib import Path
import sys

from check_interiors import ROOT, all_paths, read
sys.path.insert(0, str(ROOT / "code"))
import choose as selector


def fixed_background(rows):
    choices = (min(v for v in row if not selector.LOW[v]) for row in rows)
    return tuple((v, v) for v in choices)


def compare(group, endpoints, key, steps):
    """Sort each fixed-length list using ordinary tuples, without shuffle ranks."""
    by_length = defaultdict(list)
    for p in group:
        by_length[len(p)-1].append(p)
    oracle = selector.Chains(endpoints)
    count = 0
    for n, paths in by_length.items():
        assert oracle.size(n) == len(paths)
        for j, path in enumerate(sorted(paths, key=key)):
            expected = steps(path)
            assert oracle.select(n, j) == expected
            assert oracle.rank(expected) == j
            count += 1
    assert sum(oracle.s[0]) == count
    return count


def one_position(cells):
    host = {}
    for name in selector.NAMES:
        rows = selector.IDEALS[name]
        background = fixed_background(rows)
        for i, row in enumerate(rows):
            for vertex in row:
                host.setdefault(vertex, (i, background))
    paths = all_paths(range(len(cells)), lambda u, w: cells[u] < cells[w])
    count = 0
    for (top, bottom), group in paths.items():
        i, background = host[top]
        pair = background[:i] + ((top, bottom),) + background[i+1:]
        count += compare(group, pair, None, lambda p: list(zip(p, p[1:])))
    assert len(paths) == 5729 and count == 41832
    print('PASS lexicographic paths in 65-coordinate embeddings, 5729 intervals, 41832 paths')


def two_positions(cells):
    def interval(w, u):
        return [j for j, s in enumerate(cells) if cells[u] <= s <= cells[w]]

    def strict(a, b):
        return a != b and all(cells[x] <= cells[y] for x, y in zip(a, b))

    def project(path):
        first, second = [path[0][0]], [path[0][1]]
        places, steps = [], []
        for j, ((a, b), (x, y)) in enumerate(zip(path, path[1:])):
            assert (a != x) != (b != y)
            if a != x:
                first.append(x)
                places.append(j)
                steps.append((a, x))
            else:
                second.append(y)
                steps.append((b, y))
        # The total length is fixed. Once the first length is chosen, the
        # second is fixed, so the suffix key is just the second vertex list.
        return (len(places), first, second, places), steps

    rows = selector.IDEALS['III']
    fixed = fixed_background(rows)
    a, b = interval(565, 530), interval(349, 299)
    assert set(a) <= set(rows[6]) and set(b) <= set(rows[7])
    paths = all_paths(list(product(a, b)), strict)
    count = 0
    for (top, bottom), group in paths.items():
        pair = fixed[:6] + tuple(zip(top, bottom)) + fixed[8:]
        count += compare(group, pair, lambda p: project(p)[0], lambda p: project(p)[1])
    assert len(paths) == 986 and count == 6984
    print('PASS explicit shuffle order on 84 states, 986 intervals, 6984 paths')


def boundary_pairs():
    data = read('data/census.json')
    cuts = checks = 0
    for name in ('all', 'terminal'):
        tables = [{(m, d): n for m, d, n in part['by_minimum_and_spread']}
                  for part in data[name]['disjoint']]
        for m, d, total in data[name]['union']['by_minimum_and_spread']:
            base = 0
            for i, table in enumerate(tables):
                n = table.get((m, d), 0)
                if not n:
                    continue
                cuts += int(base != 0)
                for j in sorted({base, base + n - 1}):
                    pair = selector.pair_at(name, m, d, j)
                    upper, lower = zip(*pair)
                    assert all(w in row for w, row in zip(upper, selector.BOXES[i], strict=True))
                    assert selector.pair_rank(name, upper[::-1], lower[3:] + lower[:3]) == (m, d, j, pair)
                    checks += 1
                base += n
            assert base == total
    print('PASS both ends of each nonempty disjoint part in all and terminal,',
          cuts, 'internal cuts and', checks, 'pair ranks')


if __name__ == '__main__':
    cells = [frozenset(r['cells']) for r in read('data/vertices.json')]
    one_position(cells)
    two_positions(cells)
    boundary_pairs()
