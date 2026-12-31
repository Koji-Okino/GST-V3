"""Supplementary finite tests using cell sets and no imports from the research code.

For each block bound, all replacements with matching ends are allowed.
For the large product, component searches use full comparability bitsets.
The predicted classifications are consulted only to compare the answers.
"""
from collections import Counter, defaultdict
from itertools import product
from pathlib import Path
import json
import resource

if not __debug__:
    raise RuntimeError("Run without -O")
resource.setrlimit(resource.RLIMIT_AS, (27_500_000_000,) * 2)
ROOT = Path(__file__).resolve().parents[1]


def read(path):
    return json.loads((ROOT / path).read_bytes())


def all_paths(vertices, less):
    """Reconstruct covers by excluding all strict intermediates."""
    lower = {v: {w for w in vertices if less(w, v)} for v in vertices}
    edges = {v: row.difference(*(lower[w] for w in row)) for v, row in lower.items()}
    paths = defaultdict(list)
    for v in vertices:
        todo = [(v,)]
        while todo:
            p = todo.pop()
            paths[v, p[-1]].append(p)
            todo.extend(p + (w,) for w in edges[p[-1]])
    return paths


def classes(group, bound):
    """The kept prefix and suffix include both block endpoints.

    Paths share a key exactly when their two middle blocks are interchangeable.
    A block of zero or one edge has no alternative saturated chain.
    """
    if len(group) == 1:
        return [1]
    parent = list(range(len(group)))

    def root(i):
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    owner = {}
    for k, p in enumerate(group):
        for i in range(len(p) - 2):
            for j in range(i + 2, min(len(p), i + bound + 1)):
                key = p[:i+1], p[j:]
                first = owner.setdefault(key, k)
                parent[root(k)] = root(first)
    return sorted(Counter(root(i) for i in range(len(group))).values())


def bounded_replacements(sets):
    local = all_paths(range(len(sets)), lambda a, b: sets[a] < sets[b])
    assert len(local) == 5729 and sum(map(len, local.values())) == 41832
    print('PASS local order from cell inclusion, 5729 intervals and 41832 paths')
    for bound, number in [(2, 104), (3, 15), (4, 0)]:
        failed = {e: sizes for e, paths in local.items()
                  if len(sizes := classes(paths, bound)) > 1}
        assert len(failed) == number, (bound, len(failed))
        print('PASS arbitrary local blocks of at most', bound,
              'steps per side, disconnected intervals', number)
        if bound == 3:
            size14 = [(a, b) for (a, b), paths in local.items()
                      if len(set().union(*paths)) == 14 and
                      len({len(p) for p in paths}) > 1 and
                      all(len({len(p) for p in paths if v in p}) == 1
                          for v in set().union(*paths) - {a, b})]
            assert len(size14) == 6 and (349, 299) in size14
            assert all(failed[e] == [1, 9] for e in size14)
            assert all(any(sets[lo] <= sets[b] <= sets[a] <= sets[hi]
                           for a, b in size14) for hi, lo in failed)
            print('PASS six 14-element witnesses split 1 + 9 and cover all 15 failures')

    def interval(top, bottom):
        return [i for i, s in enumerate(sets) if sets[bottom] <= s <= sets[top]]

    def below(a, b):
        return a != b and all(sets[x] <= sets[y] for x, y in zip(a, b))

    states = list(product(interval(565, 530), interval(349, 299)))
    small = all_paths(states, below)
    assert len(states) == 84 and len(small) == 986 and sum(map(len, small.values())) == 6984
    full = small[(565, 349), (530, 299)]
    assert classes(full, 3) == [50, 765] and classes(full, 4) == [815]
    assert all(classes(ps, 4) == [len(ps)] for ps in small.values())
    print('PASS arbitrary blocks on 84 states, full interval 50 + 765 at three, 815 at four')
    print('PASS all 986 intervals connected at four, 6984 paths in total')


def components(interior, adjacent):
    """Flood each unseen component in the induced comparability graph."""
    count = 0
    while interior:
        count += 1
        frontier = interior & -interior
        interior ^= frontier
        while frontier and interior:
            i = frontier.bit_length() - 1
            frontier ^= 1 << i
            new = interior & adjacent[i]
            interior ^= new
            frontier |= new
    return count


def large_product(sets):
    caps = read('parent/parent/data/caps.json')
    rows = [[i for i, s in enumerate(sets) if s <= set(caps[t]['failures'])]
            for t in (0, 5)]
    states = list(product(*rows))
    assert len(states) == 9800
    index = {s: i for i, s in enumerate(states)}
    lower = {i: [j for j in row if sets[j] <= sets[i]] for row in rows for i in row}
    # Only componentwise order is used here. No cover or square test enters
    # the adjacency computation or the flood fill.
    down = [0] * len(states)
    up = [0] * len(states)
    for i, (a, b) in enumerate(states):
        for state in product(lower[a], lower[b]):
            j = index[state]
            if i != j:
                down[i] |= 1 << j
                up[j] |= 1 << i
    adjacent = [a | b for a, b in zip(down, up)]
    # Each disconnected pair is recorded with its two full endpoint IDs.
    measured = {}
    totals = Counter()
    for i, (a, b) in enumerate(states):
        for state in product(lower[a], lower[b]):
            j = index[state]
            inside = down[i] & up[j]
            n = components(inside, adjacent)
            totals[n] += 1
            if n > 1:
                measured[i, j] = inside.bit_count() + 2
    assert sum(totals.values()) == 1_286_208 and max(totals) == 2
    print('PASS 9800 states and 1286208 pairs, counts by interior components',
          sorted(totals.items()))

    # Compare the *set* of disconnected pairs and each interval size to
    # the prediction from the local catalogue and the square criterion.
    bridges = {(r['upper'], r['lower']): r['size'] for r in read('data/bridges.json')}
    covers = [set(r['covers']) for r in read('data/vertices.json')]
    predicted = {}
    kinds = Counter()
    for i, (a, b) in enumerate(states):
        for x, y in product(lower[a], lower[b]):
            if a == x or b == y:
                size = bridges.get((b, y) if a == x else (a, x))
                if size is None:
                    continue
                kind = str(size)
            elif x in covers[a] and y in covers[b]:
                size, kind = 4, 'swap'
            else:
                continue
            predicted[i, index[x, y]] = size
            kinds[kind] += 1
    assert measured == predicted
    print('PASS every pair agrees, disconnected interiors', len(measured),
          'with kinds', sorted(kinds.items()))


if __name__ == '__main__':
    cells = [frozenset(t['cells']) for t in read('data/vertices.json')]
    bounded_replacements(cells)
    large_product(cells)
