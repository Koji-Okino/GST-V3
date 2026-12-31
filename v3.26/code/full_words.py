"""A* on full words of step triples for all 1,520 witnesses.

Only the placements come from the gap construction. The queue uses neither
the matrix search nor its answer. Every saved route can be replayed directly.
"""
from heapq import heappush, heappop
from itertools import count
from base import (Counter, bfs, book, cache, defaultdict, load, paths, record, src, V)
from check_gaps import realize
from direct import moves, word


@cache
def projections(endpoints, digits):
    rules = book(dict(digits))
    # The local graph is constructed by the same triple rules as the full graph.
    graph, covers = {}, defaultdict(set)
    for path in paths(*endpoints):
        w = tuple((6, a, b) for a, b in zip(path, path[1:]))
        graph[w] = list(moves(w, rules))
        for _, a, b in w:
            covers[a].add(b)
            covers[b].add(a)
    assert Counter(map(len, graph)) == {3: 3, 4: 16}
    assert all(w in graph[v] for w in graph for v in graph[w])
    dist = {x: bfs(graph, x) for x in graph}
    via = {x: {y: min(dist[x][z] + dist[z][y] for z in graph if len(z) == 3)
               for y in graph} for x in graph}
    return rules, dist, via, {a: bfs(covers, a) for a in covers}


def decompose(w, top):
    # All nonfocal factors in these examples have unique paths.
    path, seen = [], {}
    for step in w:
        if step[0] == 6:
            top = step[2]
            path.append(step)
        else:
            seen[step] = (len(seen), len(path), top)
    return tuple(path), seen


def full_search(obj):
    u, v = obj['intervals']['6'][:2]
    digits = tuple(sorted((int(r), d) for r, d in obj['digits'].items()))
    rules, dist, via, cover = projections((u, v), digits)
    for i, (a, b, p, q) in obj['intervals'].items():
        assert V[b] <= V[a] <= V[src['III'][int(i)]]
        if i != '6':
            assert len(paths(a, b)) == 1 and p == q == 0
    start, goal = word(obj, 0), word(obj, 1)
    target, end = decompose(goal, u)
    assert len(end) == len(goal) - len(target)

    def lower(w):
        # Count disjoint kinds of moves. Background steps pay for inversions.
        # If a 3-step path occurs, local edits must reach one and come back to
        # the target. Each background step crosses at least the cover distance.
        # Otherwise all paths have length 4 and each crossing shifts one cut
        # by one. Use unrestricted local distance in this second case.
        path, seen = decompose(w, u)
        assert seen.keys() == end.keys()
        mask = inv = delta = travel = 0
        for step, (_, i, x) in seen.items():
            rank, j, y = end[step]
            inv += (mask >> rank).bit_count()
            mask |= 1 << rank
            delta += abs(i - j)
            travel += cover[x][y]
        estimate = via[path][target] + travel
        if len(path) == len(target) == 4:
            estimate = min(estimate, dist[path][target] + delta)
        return inv + estimate

    # Reopen an improved label. Admissibility alone suffices for termination
    # on extraction of the target, since the state is the entire history.
    serial = count()
    queue = [(lower(start), 0, next(serial), start)]
    best, parent = {start: 0}, {}
    while queue:
        _, neg, _, w = heappop(queue)
        if best[w] != -neg:
            continue
        if w == goal:
            route = []
            while w != start:
                w, index = parent[w]
                route.append(index)
            route.reverse()
            assert len(route) == -neg
            for index in route:
                w = list(moves(w, rules))[index]
            assert w == goal
            return route
        g = 1 - neg
        for index, x in enumerate(moves(w, rules)):
            if x not in best or g < best[x]:
                best[x] = g
                parent[x] = (w, index)
                heappush(queue, (g + lower(x), -g, next(serial), x))
    raise AssertionError("unreachable target")


def run():
    cases, counts = [], Counter()
    for e, digits, p, q, k, L, lo, hi in load('results/gaps.json'):
        obj = realize(e, digits, p, q, k, L)
        route = full_search(obj)
        # Independently count reversed pairs of background step triples.
        a, b = [[x for x in word(obj, s) if x[0] != 6] for s in (0, 1)]
        K = sum(b.index(x) > b.index(y) for i, x in enumerate(a) for y in a[i+1:])
        assert len(route) == K + hi == K + lo + 1
        counts[len(L)] += 1
        cases.append([K, len(route), route])
    assert len(cases) == 1520 and (counts[10], counts[12]) == (80, 16)
    assert sum(c[1] for c in cases) == 29048
    assert min(c[1] for c in cases) == 7 and max(c[1] for c in cases) == 55
    long = Counter((len(row[5]), case[0], case[1]) for row, case
                   in zip(load('results/gaps.json'), cases) if len(row[5]) >= 10)
    assert long == {(10, 9, 45):48, (10, 9, 46):32, (12, 11, 55):16}
    record('routes.json', cases)
    print('PASS 29048 moves. Large cases (events, inversions, distance)', sorted(long.items()))
    print('PASS full-word A* and route replay', len(cases), 'by event count', sorted(counts.items()))


if __name__ == '__main__':
    run()
