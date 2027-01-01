"""Validate a finite binary-prefix impossibility certificate without a solver.

The verifier reconstructs the next-bit conflict graph and checks that every
component orientation, modulo swapping the two child labels, is excluded.
It does not import or invoke the search implementation.
"""
from itertools import combinations, product


def verify(n, cells, proof):
    constraints = [(set(vs), (len(vs)-1).bit_length()) for vs in cells]
    checked = set()
    counters = dict(nodes=0, orientations=0, capacity_exclusions=0,
                    child_exclusions=0, nonbipartite_nodes=0)

    def visit(key):
        if key in checked:
            return
        h, bitmask = map(int, key.split(':'))
        vertices = {v for v in range(n) if bitmask & (1 << v)}
        assert bitmask >= 0 and bitmask < 1 << n
        relevant = [(C & vertices, b) for C, b in constraints
                    if len(C & vertices) >= 2]
        assert relevant, 'An unconstrained prefix class is feasible'
        node = proof[key]
        impossible_capacity = any(b <= h or len(C) > 2**(b-h)
                                  for C, b in relevant)
        if impossible_capacity:
            assert node['kind'] == 'capacity'
            checked.add(key)
            counters['nodes'] += 1
            return
        adjacency = {v: set() for v in vertices}
        for C, b in relevant:
            if b == h+1:
                assert len(C) == 2
                a, z = sorted(C)
                adjacency[a].add(z)
                adjacency[z].add(a)
        assigned = {}
        components = []
        odd = False
        for root in sorted(vertices):
            if root in assigned:
                continue
            assigned[root] = False
            frontier = [root]
            pair = [set(), set()]
            while frontier:
                a = frontier.pop(0)
                pair[int(assigned[a])].add(a)
                for z in sorted(adjacency[a]):
                    if z not in assigned:
                        assigned[z] = not assigned[a]
                        frontier.append(z)
                    elif assigned[z] == assigned[a]:
                        odd = True
            components.append(pair)
        if odd:
            assert node['kind'] == 'nonbipartite'
            counters['nonbipartite_nodes'] += 1
        else:
            assert node['kind'] == 'exhausted'
            expected = set()
            for choices in product((0, 1), repeat=len(components)-1):
                left = set(components[0][0])
                for component, choice in zip(components[1:], choices):
                    left.update(component[choice])
                expected.add(sum(1 << v for v in left))
            branches = node['branches']
            supplied = [int(mask) for mask, _ in branches]
            assert len(supplied) == len(set(supplied))
            assert set(supplied) == expected, 'Missing or extra orientations'
            for left_mask, reason in branches:
                left = {v for v in vertices if left_mask & (1 << v)}
                right = vertices - left
                counters['orientations'] += 1
                exceeds = any(max(len(C & left), len(C & right)) > 2**(b-h-1)
                              for C, b in relevant)
                if reason == 'capacity':
                    assert exceeds
                    counters['capacity_exclusions'] += 1
                else:
                    assert not exceeds
                    child_h, child_mask = map(int, reason.split(':'))
                    assert child_h == h+1
                    assert child_mask in (left_mask, bitmask ^ left_mask)
                    assert child_mask != bitmask, 'Unsplit recursion is not a proof'
                    visit(reason)
                    counters['child_exclusions'] += 1
        checked.add(key)
        counters['nodes'] += 1

    visit(f'0:{(1 << n)-1}')
    assert set(proof) == checked, 'Unreachable proof nodes'
    return counters


def verify_instance(document):
    """Reconstruct the three-coordinate cells by row/triangle formulas.

    This route does not import cells.py, the graph helpers, or the searcher.
    It applies to the two distributed instances, both with s < 98.
    """
    s, cap = document['storage'], document['cap']
    assert 54 <= s < 98 and s % 2 == 0 and document['dimension'] == 3
    D = (s-54)//2
    cut = (s-76)//2
    def phi(a,b):
        return (None, None if a <= cut else a, b)
    signatures = sorted({phi(a,b) for b in range(cap+1) for a in range(b+1)},
                        key=lambda x: tuple(-1 if v is None else v for v in x))
    assert [list(x) for x in signatures] == document['saved']
    ids = {x:i for i,x in enumerate(signatures)}
    max_bits = max((len(r['vertices'])-1).bit_length() for r in document['cells'])
    all_sets = set()
    for b in range(cap+1):
        for c in range(max(0,cut),b+1):
            for d in range(min(c,D)+1):
                v = frozenset(ids[phi(a,b)] for a in range(d,c+1))
                if 2 <= len(v) <= 1 << max_bits:
                    all_sets.add(v)
    for c in range(cap+1):
        for d in range(min(c,D)+1):
            v = frozenset(ids[phi(a,b)] for b in range(d,c+1)
                          for a in range(d,b+1))
            if 2 <= len(v) <= 1 << max_bits:
                all_sets.add(v)
    supplied = [frozenset(r['vertices']) for r in document['cells']]
    assert len(supplied) == len(set(supplied))
    assert set(supplied) == all_sets
    for record in document['cells']:
        t,d,final = record['time'], record['d'], record['final']
        assert t >= s and 0 <= d <= D
        assert final[:2] == [None,None]
        if final[2] is None:
            c = min(cap,(t-98)//2)
            values = {ids[phi(a,b)] for b in range(d,c+1)
                      for a in range(d,b+1)}
        else:
            b = final[2]
            assert 0 <= b <= cap and 98+2*b > t
            c = min(b,(t-76)//2)
            values = {ids[phi(a,b)] for a in range(d,c+1)}
        assert values == set(record['vertices'])
    result = verify(len(signatures), [r['vertices'] for r in document['cells']],
                    document['proof'])
    assert result == document['verification']
    return result


if __name__ == '__main__':
    import json
    import resource
    from pathlib import Path
    resource.setrlimit(resource.RLIMIT_AS,(27_500_000_000,27_500_000_000))
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    for name in ('obstruction.json','obstruction_66.json'):
        doc=json.loads(Path(__file__).with_name(name).read_text())
        print('PASS',name,verify_instance(doc))
