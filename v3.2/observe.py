"""Decode the radius-31 induced ball from adjacency and its marked root.

No original vertex labels, lane names, array, time, gaps or full graph enter
decode_ball(). The input is promised to come from the specified graph model.
"""
from collections import deque
from itertools import permutations
import random

PERM = tuple(bytes.maketrans(bytes(range(8)), bytes(
    sum(p[j] for j in range(3) if d & (1 << j)) for d in range(8)))
    for p in permutations((1, 2, 4)))


def canonical_window(a):
    b = bytes(a)
    return min(x.translate(p) for x in (b, b[::-1]) for p in PERM)


def window(a):
    return [int(a[i % len(a)]) for i in range(-17, 24)]


def decode_ball(g, root):
    """Return the 41 readable digits, up to reversal and common lane names."""
    assert len(g[root]) == 3
    leafdist = {v: 0 for v in range(len(g)) if len(g[v]) == 1}
    todo = deque(leafdist)
    while todo:
        v = todo.popleft()
        if leafdist[v] == 5:
            continue
        for u in g[v]:
            if u not in leafdist:
                leafdist[u] = leafdist[v] + 1
                todo.append(u)

    def one(items):
        x, = items
        return x

    def near(v, d):
        return leafdist.get(v, 99) <= d

    def parts(r):
        f = one(u for u in g[r] if near(u, 4))
        z = one(u for u in g[f] if u != r and near(u, 3))
        s = one(g[f] - {r, z})
        return f, z, s

    def bit(r):
        f, z, _ = parts(r)
        a, b = g[z] - {f}
        seen = {z, a}
        todo = [a]
        for v in todo:
            for u in g[v] - seen:
                seen.add(u)
                todo.append(u)
        return int(b in seen)

    fs = sorted(g[root])
    rs = []
    for f in fs:
        z = one(u for u in g[f] if u != root and near(u, 3))
        rs.append(one(g[f] - {root, z}))
    zero = sum(bit(r) << j for j, r in enumerate(rs))

    def walk(first_rail):
        current = rs[:]
        previous = None
        out = []
        for step in range(20):
            f0, _, _ = parts(current[0])
            chosen = first_rail if step == 0 else one(g[current[0]] - {f0, previous})
            destination = parts(chosen)[2]
            next_row = []
            for r in current:
                f, _, _ = parts(r)
                next_row.append(one(u for u in g[r] - {f} if parts(u)[2] == destination))
            previous, current = current[0], next_row
            out.append(sum(bit(r) << j for j, r in enumerate(current)))
        return out

    neighbours = sorted(g[rs[0]] - {fs[0]})
    left, right = (walk(v) for v in neighbours)
    return left[::-1] + [zero] + right


def relabelled_ball(g, root, radius=31, seed=0):
    """Construct a test input; this function is separate from the decoder."""
    distances = {root: 0}
    todo = deque([root])
    while todo:
        v = todo.popleft()
        if distances[v] == radius:
            continue
        for u in g[v]:
            if u not in distances:
                distances[u] = distances[v] + 1
                todo.append(u)
    vertices = sorted(distances)
    random.Random(seed).shuffle(vertices)
    renaming = {v: i for i, v in enumerate(vertices)}
    ball = [{renaming[u] for u in g[v] if u in renaming} for v in vertices]
    return ball, renaming[root]
