"""Direct six-bit deletion enumeration using the 39 disjoint witness choices.
Uses only the two lists of labels, the catalogue, and the ten packing pairs.
The stored optimum designs are loaded solely for comparison at the end.
"""
import resource
resource.setrlimit(resource.RLIMIT_AS, (27_500_000_000, 27_500_000_000))
import csv
import json
from itertools import combinations, product
from math import prod
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
if not __debug__:
    raise RuntimeError("Use Python with assertions enabled")


def load(path):
    return json.loads((ROOT / path).read_text(encoding='utf-8'))


def violations(labels, cells):
    assert len(labels) == len(set(labels)) == 45 and min(labels) >= 0 and max(labels) < 64
    return frozenset(j for j, cell in enumerate(cells)
                     if len({labels[i] % (1 << (len(cell)-1).bit_length())
                             for i in cell}) != len(cell))


def main():
    def table(name, field):
        with (ROOT / name).open(encoding='utf-8', newline='') as f:
            return [frozenset(map(int, r[field].split())) for r in csv.DictReader(f)]

    cells = table('reproduction/index/cells.csv', 'states')
    a = table('upstream/catalogue.csv', 'six_bit_ids')
    assert cells[139] == set(range(45)) and len(cells) == 140
    assert len(a) == len(set(a)) == 204 and all(len(s) == 37 and 139 not in s for s in a)
    queries = {s - {c} for s in a for c in s}
    assert len(queries) == 6868
    common = frozenset.intersection(*a)
    pack = [a[0] - {c} for c in sorted(common)]
    pack.extend(a[i] - {c} for i, c in load('evidence/deletion_pack.json'))
    assert len(pack) == len(set(pack)) == 39 and set(pack) <= queries
    pairs = list(combinations(pack, 2))
    assert len(pairs) == 741 and all(any(s <= (x | y) for s in a) for x, y in pairs)
    print('PASS 39 six-bit deletion queries, 741 incompatible pairs by containment')
    for size, path in [(66, 'evidence/records.json'), (72, 'upstream/records72.json')]:
        bank = load(path)
        bad = {i: violations(row['labels'], cells)
               for i, row in enumerate(bank) if row['bits'] == 6}
        assert set(bad) == set(range(size)) - {20}

        def witnesses(q):
            return tuple(j for j, v in bad.items() if q.isdisjoint(v))

        pools = [witnesses(q) for q in pack]
        assert all(pools) and all(set(x).isdisjoint(y) for x, y in combinations(pools, 2))
        # At size 39 there must be exactly one record from each pool.
        # Deduplication of the edge masks preserves the test on all 6,868 queries.
        edges = sorted({sum(1 << j for j in witnesses(q)) for q in queries},
                       key=lambda x: (x.bit_count(), x))
        assert edges[0]
        found = set()
        trials = 0
        for choice in product(*pools):
            trials += 1
            mask = sum(1 << j for j in choice)
            if all(mask & edge for edge in edges):
                found.add(tuple(sorted(choice)))
        assert trials == prod(map(len, pools))
        stored = load('evidence/deletion_designs%d.json' % size)
        assert all(20 in s and len(s) == 40 for s in stored)
        assert len(stored) == len(found) == 128
        assert found == {tuple(sorted(set(s) - {20})) for s in stored}
        print('PASS', size, 'records,', trials, 'choices, 6868 queries, 128 optimal designs')


if __name__ == '__main__':
    main()
