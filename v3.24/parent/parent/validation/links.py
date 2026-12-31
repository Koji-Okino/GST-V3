"""Require the same single component pair for every option of each active row.

Build paths from the cell sets as in equality.py. Recover the components
from forced substitutions and test every occurrence of each variable side.
"""
from collections import defaultdict
from math import prod
from equality import V, paths, book, read


def edges(ps, sides):
    left, right = map(tuple, sides)
    for p in ps:
        if left[0] in p:
            k = p.index(left[0])
            if p[k:k+len(left)] == left:
                q = p[:k] + right + p[k+len(left):]
                assert q in ps
                yield p, q


def check(ideal, source, expected):
    ps = paths(source, 443)
    cert = read('data/'+ideal+'.json')['proof']
    variables = {r['row']: r['options'] for r in read('parent/data/catalogue.json')['variables']}
    active = {i: opts for i, opts in variables.items()
              if V[book[i]['upper']] <= V[source] and V[443] <= V[book[i]['lower']]}
    assert set(active) == set(expected)
    adj = defaultdict(set)
    for i, r in enumerate(book):
        if i in variables or not (V[r['upper']] <= V[source] and V[443] <= V[r['lower']]):
            continue
        for p, q in edges(ps, r['sides']):
            adj[p].add(q)
            adj[q].add(p)
    assert sum(map(len, adj.values())) == 2*cert['forced_edges']
    comp = {}
    counts = []
    for p in ps:
        if p in comp:
            continue
        todo = [p]
        comp[p] = len(counts)
        for t in todo:
            for u in adj[t]:
                if u not in comp:
                    comp[u] = comp[p]
                    todo.append(u)
        assert len({len(t) for t in todo}) == 1
        counts.append([len(p)-1, len(todo)])
    assert counts == [row[:2] for row in cert['components']]
    assert len(ps) == cert['paths'] and len(comp) == len(ps)
    assert {str(k): list(v) for k, v in expected.items()} == cert['links']
    for i, opts in sorted(active.items()):
        for sides in opts:
            pairs = {tuple(sorted((comp[p], comp[q]))) for p, q in edges(ps, sides)}
            assert pairs == {expected[i]}, (ideal, i, pairs)
    assert prod(map(len, active.values())) == cert['assignment_count']
    print('PASS', ideal, len(ps), 'paths,', len(counts), 'forced components,',
          len(active), 'rows,', sum(map(len, active.values())), 'options, one common pair per row')


if __name__ == '__main__':
    check('III', 571, {626:(0,1), 631:(2,3), 689:(0,1), 705:(2,3), 718:(0,3),
                      725:(1,2), 736:(1,2), 745:(1,2), 756:(0,1)})
    check('II', 584, {767:(0,1)})
