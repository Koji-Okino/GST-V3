"""Deterministic binary prefix codes for the union of two laminar families.

The one-step balancing fact is classical. This implementation uses two
matchings and iterates their bipartite union inside each prefix class.
Codeword integers are transmitted least-significant bit first.
"""

def ordered(family):
    return sorted({frozenset(c) for c in family if c},
                  key=lambda c: (len(c), tuple(sorted(c))))


def is_laminar(family):
    sets = ordered(family)
    return all(not a & b or a <= b or b <= a
               for i, a in enumerate(sets) for b in sets[i+1:])


def _matching(vertices, family):
    """Bottom-up pairing; each laminar cell has at most one external mate."""
    used = set()
    edges = []
    for cell in ordered(list(family) + [vertices]):
        free = sorted(cell - used)
        for i in range(0, len(free)-1, 2):
            u, v = free[i:i+2]
            edges.append((u, v))
            used.update((u, v))
    return edges


def split(vertices, first, second):
    adjacency = {v: set() for v in vertices}
    for family in (first, second):
        for u, v in _matching(vertices, family):
            adjacency[u].add(v)
            adjacency[v].add(u)
    color = {}
    for root in sorted(vertices):
        if root in color:
            continue
        color[root] = 0
        stack = [root]
        while stack:
            u = stack.pop()
            for v in sorted(adjacency[u]):
                if v in color:
                    assert color[v] != color[u]
                else:
                    color[v] = 1 - color[u]
                    stack.append(v)
    return tuple(frozenset(v for v in vertices if color[v] == bit)
                 for bit in (0, 1))


def prefix_code(n, first, second):
    """Return n labels and the minimum globally injective bit length.

    Empty cells are ignored. Labels are globally distinct; each input cell
    is distinct already modulo 2**ceil(log2(cell size)).
    """
    if not isinstance(n, int) or n < 0:
        raise ValueError('n must be a nonnegative integer')
    universe = frozenset(range(n))
    families = tuple(ordered(f) for f in (first, second))
    for family in families:
        if any(not c <= universe for c in family) or not is_laminar(family):
            raise ValueError('Expected two laminar families on range(n)')
    labels = [0] * n

    def visit(vertices, current, depth):
        if len(vertices) <= 1:
            return
        left, right = split(vertices, *current)
        assert abs(len(left)-len(right)) <= 1
        for bit, child in enumerate((left, right)):
            for v in child:
                labels[v] |= bit << depth
            restricted = tuple(ordered(c & child for c in f) for f in current)
            visit(child, restricted, depth+1)

    visit(universe, families, 0)
    length = max(0, (n-1).bit_length()) if n else 0
    return labels, length
