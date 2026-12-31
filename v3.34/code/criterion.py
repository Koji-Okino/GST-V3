"""Closed predicates and exact capacity counts for GST v3.34.

This module does not read any inherited classification or witness table.
Counts below count allocation certificates, not interleaved histories.
"""
import resource
from collections import Counter
from functools import cache
from itertools import product

LIMIT = 27_500_000_000
if not __debug__:
    raise RuntimeError('Keep assertions enabled')
resource.setrlimit(resource.RLIMIT_AS, (LIMIT, LIMIT))
RECORDS = (2, 3, 7, 12, 14, 15, 16, 17, 18)
HEIGHTS = (4, 4, 7, 4, 2, 9, 2, 7, 2)
REST = tuple(r for r in RECORDS if r != 3)
REST_HEIGHTS = tuple(h for r, h in zip(RECORDS, HEIGHTS) if r != 3)
ODD_HOLES = (1, 3, 5)
EXTRA = (21, 14, 14, 5, 7)
FORWARD_EXCEPTIONS = ((21, 15, 15, 5, 6), (23, 15, 15, 3, 8))
REVERSE_EXCEPTIONS = ((18, 15, 15, 8, 3), (20, 15, 15, 6, 5))
FPAIRS = ((0, 3), (0, 4), (1, 3), (1, 4))
RPAIRS = tuple((j, i) for i, j in FPAIRS)
FMASK = sum(1 << (8*i+j) for i, j in FPAIRS)
RMASK = sum(1 << (8*i+j) for i, j in RPAIRS)


def in_domain(t):
    if len(t) != 5 or any(type(x) is not int for x in t):
        return False
    a, b, c, e, f = t
    return min(t) >= 0 and c+f <= a <= 41 and b+e <= 41-a and 2*b >= a+e+2 and 2*c >= 42-a+f


def domain():
    return tuple((a, b, c, e, f)
                 for a in range(42) for b in range(42-a)
                 for c in range(a+1) for e in range(42-a-b)
                 for f in range(a-c+1)
                 if 2*b >= a+e+2 and 2*c >= 42-a+f)


def closed(t):
    t = tuple(t)
    if not in_domain(t):
        return dict(status='outside_domain', minimum_changes=None, direction='not_applicable', pair_mask=0)
    a, b, c, e, f = t
    A = c+f == a and f in ODD_HOLES
    B = b+e == 41-a and e in ODD_HOLES
    if c == a-1 and f == 1 and b == 40-a and e == 1:
        return dict(status='impossible', minimum_changes=-1, direction='not_applicable', pair_mask=0)
    if not (A or B or t == EXTRA):
        return dict(status='matching', minimum_changes=0, direction='not_applicable', pair_mask=0)
    if (c == a-1 and f == 1) or t in FORWARD_EXCEPTIONS:
        direction, mask = 'forward_only', FMASK
    elif (b == 40-a and e == 1) or t in REVERSE_EXCEPTIONS:
        direction, mask = 'reverse_only', RMASK
    else:
        direction, mask = 'both', FMASK | RMASK
    return dict(status='one_change', minimum_changes=1, direction=direction, pair_mask=mask)


def capacity_polynomial(heights):
    """Coefficients of product_j(sum_i X_i**h_j); bins C,F,B,E."""
    coefficients = {(0, 0, 0, 0): 1}
    witnesses = {(0, 0, 0, 0): ()}
    for h in heights:
        nxt, words = Counter(), {}
        for q, multiplicity in sorted(coefficients.items()):
            for color in range(4):
                key = list(q)
                key[color] += h
                key = tuple(key)
                nxt[key] += multiplicity
                word = witnesses[q] + (color,)
                if key not in words or word < words[key]:
                    words[key] = word
        coefficients, witnesses = dict(nxt), words
    assert sum(coefficients.values()) == 4**len(heights)
    return coefficients, witnesses


class Capacities:
    def __init__(self, heights):
        self.heights = tuple(heights)
        self.total = sum(heights)
        self.coefficients, self.witnesses = capacity_polynomial(self.heights)
        self.witnesses_by_a = [[] for _ in range(self.total+1)]
        for q, word in sorted(self.witnesses.items()):
            self.witnesses_by_a[q[0]+q[1]].append((q, word))
        self.width = self.total+2
        n = self.width
        self.prefix = [[[0]*n for _ in range(n)] for _ in range(self.total+1)]
        for (C, F, B, E), multiplicity in self.coefficients.items():
            assert C+F+B+E == self.total
            self.prefix[C+F][C+1][B+1] = multiplicity
        for grid in self.prefix:
            for i in range(1, n):
                for j in range(1, n):
                    grid[i][j] += grid[i-1][j]+grid[i][j-1]-grid[i-1][j-1]

    def count(self, t):
        a, b, c, e, f = t
        if min(t) < 0 or a > self.total or c+f > a or b+e > self.total-a:
            return 0
        grid = self.prefix[a]
        hi_c, hi_b = a-f+1, self.total-a-e+1
        return grid[hi_c][hi_b]-grid[c][hi_b]-grid[hi_c][b]+grid[c][b]

    def witness(self, t):
        a, b, c, e, f = t
        if min(t) < 0 or a > self.total:
            return None
        for q, word in self.witnesses_by_a[a]:
            C, F, B, E = q
            if C+F == a and C >= c and F >= f and B >= b and E >= e:
                return q, word
        return None


def mixed_local(direction):
    """The 27 nonmatching contributions for path 0->3 or 3->0."""
    q = set()
    if direction == 'forward':
        for c, f in ((0, 0), (1, 0), (0, 1)):
            for b, e in {(k, 0) for k in range(4)} | {(0, k) for k in range(4)}:
                q.add((1, b, c, e, f))
        q.update((4, 0, k, 0, 1) for k in range(1, 4))
        q.update((0, 1, 0, k, 0) for k in range(1, 4))
    elif direction == 'reverse':
        for b, e in ((0, 0), (1, 0), (0, 1)):
            for c, f in {(k, 0) for k in range(4)} | {(0, k) for k in range(4)}:
                q.add((3, b, c, e, f))
        q.update((4, 0, 1, 0, k) for k in range(1, 4))
        q.update((0, k, 0, 1, 0) for k in range(1, 4))
    else:
        raise ValueError('Unknown direction')
    assert len(q) == 27
    return tuple(sorted(q))


@cache
def engines():
    return Capacities(HEIGHTS), Capacities(REST_HEIGHTS)


def exact_counts(t):
    full, rest = engines()
    values = [full.count(t)]
    for direction in ('forward', 'reverse'):
        values.append(sum(rest.count(tuple(x-y for x, y in zip(t, u))) for u in mixed_local(direction)))
    return tuple(values)


def G(m):
    return 2*(m+1)+m*(m+1)//2+m*m//4


def H(m):
    return G(m)-(m+1)


def forced_counts(a):
    forward = (G(26-a)-int(a <= 25) if 15 <= a <= 26 else 0) + int(a in (21, 23))
    reverse = (H(a-14)-int(a >= 15) if 14 <= a <= 25 else 0) + int(a in (18, 20))
    return forward, reverse


if __name__ == '__main__':
    import argparse, json
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('profile', nargs=5, type=int)
    args = parser.parse_args()
    print(json.dumps(dict(profile=args.profile, **closed(args.profile)), indent=2))
