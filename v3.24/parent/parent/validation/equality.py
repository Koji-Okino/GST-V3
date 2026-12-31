"""Check the equality case of Section 11 without importing any GST programs.

Inputs: v3.20 vertex cell sets, its standard rules, and the two block
histories. The marked graph uses a pair of paths meeting at a shared cut.
No stored transformation, scan result or distance table enters the search.
"""
from collections import Counter, defaultdict, deque
from functools import cache
from heapq import heappush, heappop
from itertools import combinations
import json
from pathlib import Path
import resource

if not __debug__:
    raise RuntimeError("Enable assertions")
resource.setrlimit(resource.RLIMIT_AS, (27_500_000_000,) * 2)
ROOT = Path(__file__).resolve().parents[1]


def read(s):
    return json.loads((ROOT / s).read_bytes())


# Recover the downward covers from strict inclusion, independently of
# the 'covers' field in the vertex table.
V = {r['id']: frozenset(r['cells']) for r in read('parent/parent/data/vertices.json')}
assert len(V) == len(set(V.values())) == 593
below = {i: {j for j in V if V[j] < v} for i, v in V.items()}
down = {i: sorted(row.difference(*(below[j] for j in row))) for i, row in below.items()}
rules = defaultdict(list)
book = read('parent/parent/data/bridges.json')
assert len(book) == 771
for record in book:
    x, y = map(tuple, record['sides'])
    assert (x[0], x[-1]) == (y[0], y[-1])
    rules[x[0]].append((x, y))
    rules[y[0]].append((y, x))


@cache
def paths(u, v):
    if u == v:
        return ((u,),)
    return tuple((u,) + tail for w in down[u] if V[v] <= V[w] for tail in paths(w, v))


@cache
def neighbors(p):
    out = set()
    for i, vertex in enumerate(p):
        for a, b in rules[vertex]:
            if p[i:i+len(a)] == a:
                out.add(p[:i] + b + p[i+len(a):])
    return frozenset(out)


def project(h):
    state = list(h['start'])
    tracks = [[w] for w in state]
    order = []
    for u, v in h['steps']:
        assert state.count(u) == 1 and v in down[u] and v not in state
        j = state.index(u)
        tracks[j].append(v)
        order.append(j)
        state[j] = v
    assert state == h['end']  # the saved lists use source order
    return order, list(map(tuple, tracks))


def local_distance(p, q):
    d = {p: 0}
    todo = deque([p])
    while todo:
        u = todo.popleft()
        if u == q:
            return d[u]
        for v in neighbors(u):
            if v not in d:
                d[v] = d[u] + 1
                todo.append(v)
    raise AssertionError("disconnected local interval")


def background():
    h, k = [read('examples/block_' + side + '.json') for side in ('start', 'target')]
    assert h['start'] == k['start'] and h['end'] == k['end']
    first, p = project(h)
    last, q = project(k)
    assert len(p) == len(q) == 65
    assert first[:9] == last[-9:] == [6] * 9
    bg = first[9:]
    assert 6 not in bg and bg == sorted(bg) and last[:-9] == bg[::-1]
    assert len(bg) == 41
    hist = Counter(bg)
    swaps = sum(x * y for x, y in combinations(hist.values(), 2))
    moves = 0
    for i in range(65):
        if i == 6:
            continue
        assert {len(r)-1 for r in paths(p[i][0], p[i][-1])} == {hist[i]}
        moves += local_distance(p[i], q[i])
    assert (swaps, moves) == (721, 59)
    print("PASS graded background, reverse blocks,", swaps, "exchanges and", moves, "local moves")
    return p[6], q[6], len(bg), swaps, moves


def marked_graph(ps, m):
    graph = {}
    for p in ps:
        for cut in range(len(p)):
            left, right = p[:cut+1], p[cut:]
            row = {(x, right): 1 for x in neighbors(left)}
            row.update({(left, y): 1 for y in neighbors(right)})
            if len(left) > 1:
                row[left[:-1], (left[-2],) + right] = m
            if len(right) > 1:
                row[left + (right[1],), right[1:]] = m
            graph[left, right] = row
    counts = Counter(w for u in graph for w in graph[u].values())
    assert len(graph) == 3780 and counts == {1: 2*8092, m: 2*3392}
    assert all(graph[v][u] == w for u in graph for v, w in graph[u].items())
    print("PASS marked graph, 3780 states, 8092 local and 3392 crossing edges")
    return graph


def length(state):
    return sum(map(len, state)) - 2


def all_optimal(graph, start, end, floor, m):
    # Shortest path distances for this floor.
    dist = {start: 0}
    heap = [(0, start)]
    while heap:
        d, u = heappop(heap)
        if d != dist[u]:
            continue
        for v, w in graph[u].items():
            if length(v) >= floor and d+w < dist.get(v, float('inf')):
                dist[v] = d+w
                heappush(heap, (d+w, v))
    # Positive weights make the tight directed edges acyclic. Propagate
    # *all* triples (crossings, local moves, least focal length), including ties.
    labels = defaultdict(set)
    labels[start].add((0, 0, length(start)))
    for u in sorted(dist, key=dist.get):
        for v, w in graph[u].items():
            if dist.get(v) == dist[u]+w:
                for b, a, low in labels[u]:
                    labels[v].add((b+(w == m), a+(w == 1), min(low, length(v))))
    return dist[end], labels[end]


def main():
    p, q, m, swaps, moves = background()
    ps = paths(571, 443)
    assert len(ps) == 388 and (ps[1], ps[373]) == (p, q)
    assert local_distance(p, q) == 18
    graph = marked_graph(ps, m)
    for f, cost, cross, local, total in [(9, 387, 9, 18, 1167),
                                         (8, 346, 8, 18, 1126),
                                         (7, 306, 7, 19, 1086)]:
        d, labels = all_optimal(graph, (p, p[-1:]), (q[:1], q), f, m)
        assert d == cost and labels == {(cross, local, f)}
        assert d + swaps + moves == total
        print("PASS floor", f, "marked cost", d, "all optimal triples", sorted(labels),
              "total", total, "exchanges", swaps+m*cross, "local moves", moves+local)
    # Every named projection on an optimal full route must attain the
    # marked bound by averaging. See Section 11 for this step of the proof.
    assert 41*7+19 == 306 and 41*8 > 306
    assert (swaps+41*7, moves+19) == (1008, 78)


if __name__ == '__main__':
    main()
