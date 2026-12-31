"""Test the exchange bound on the critical interval with one marked step.

Allow every side choice at once, changing the choice between moves if useful.
All substitutions cost zero in this test. Moving a marker by one step costs one.
This relaxation is used only to test the exchange certificate in Lemma 3.
"""
from collections import defaultdict, deque, Counter
import audit as ref

if not __debug__:
    raise RuntimeError('Enable assertions')


def main():
    paths = ref.paths[383, 302]
    assert len(paths) == 335
    substitutions = defaultdict(set)
    for menu in ref.variants:
        for a, b in menu:
            substitutions[a].add(b)
            substitutions[b].add(a)
    # A state (p,k) has one external step immediately after k local steps.
    states = {(p, k) for p in paths for k in range(len(p))}
    graph = {s: set() for s in states}
    count = Counter()
    for p, k in states:
        adjacent = graph[p, k]
        for v in (k-1, k+1):
            if 0 <= v < len(p):
                adjacent.add(((p, v), 1))
        for i in range(len(p)-2):
            for j in range(i+2, min(i+5, len(p))):
                if i < k < j:
                    continue
                for new in substitutions.get(p[i:j+1], ()):
                    q = p[:i] + new + p[j+1:]
                    v = k if k <= i else k + len(q) - len(p)
                    assert (q, v) in states and q[v] == p[k]
                    adjacent.add(((q, v), 0))
    for s, entries in graph.items():
        for t, cost in entries:
            assert (s, cost) in graph[t]
            count['exchange' if cost else 'length-changing' if len(t[0]) != len(s[0])
                  else 'length-preserving'] += 1
    assert all(n % 2 == 0 for n in count.values())
    assert count['length-changing'] > 0
    assert len(states) == 2660
    print('PASS', len(states), 'marked states. Undirected edges:',
          {k: count[k]//2 for k in sorted(count)})

    vertices = {p[k] for p, k in states}
    assert len(vertices) == 56
    # Compare 0-1 distances from a representative at each observed vertex
    # with ordinary Hasse distances computed directly from the cover relation.
    for a in sorted(vertices):
        queue = [a]
        hd = {a: 0}
        for u in queue:
            for v in vertices:
                if v not in hd and (v in ref.edge[u] or u in ref.edge[v]):
                    queue.append(v)
                    hd[v] = hd[u]+1
        start = min(s for s in states if s[0][s[1]] == a)
        todo = deque([start])
        dist = {start: 0}
        while todo:
            s = todo.popleft()
            for t, cost in graph[s]:
                x = dist[s]+cost
                if t not in dist or x < dist[t]:
                    dist[t] = x
                    if cost:
                        todo.append(t)
                    else:
                        todo.appendleft(t)
        assert len(dist) == len(states)
        assert all(dist[p,k] == hd[p[k]] for p, k in states)
        if a == 381:
            assert hd[356] == 7
            assert [sum(d == k for d in hd.values()) for k in range(8)] == [1,5,10,13,13,9,4,1]
        if a == 383:
            assert hd[302] == 6
    print('PASS', len(vertices)*len(states), 'distance comparisons including all marker locations')
    print('PASS minimum exchanges from 381 to 356 = 7, from 383 to 302 = 6')


if __name__ == '__main__':
    main()
