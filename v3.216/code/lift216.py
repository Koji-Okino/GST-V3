"""Exact finite checks for the reflected-column right inverse.

The incidence test uses labelled block assignments and no polynomial
expansion. The small-ring test expands the full permutation sum over Q.
All assertions concern finite examples.
"""
from pathlib import Path
from runpy import run_path

run_path(str(Path(__file__).resolve().with_name("limit.py")))

from collections import Counter
from functools import cache
from itertools import combinations, permutations
from math import factorial, prod

from flint import fmpq_mpoly_ctx


def partitions(n, cap):
    if not n:
        yield ()
    for a in range(min(n, cap), 0, -1):
        for tail in partitions(n-a, a):
            yield (a,) + tail


def diagram(shape, L, mirror=True):
    boxes = [(i, a) for i, size in enumerate(shape) for a in range(1, size+1)]
    edges = []
    for i, (r, a) in enumerate(boxes):
        for j, (s, b) in enumerate(boxes[:i]):
            multiplicity = int(a == b) + int(mirror and a+b == L+1)
            if r != s and multiplicity:
                edges.append((i, j, 2*multiplicity))
    return [a for _, a in boxes], edges


def normalization(shape, L):
    h = [sum(size >= a for size in shape) for a in range(L+1)]
    count = prod(factorial(size) for size in shape)
    for a in range(1, L//2+1):
        b = L+1-a
        count *= factorial(h[b])*factorial(h[a]-h[b])
    if L % 2:
        count *= factorial(h[(L+1)//2])
    return count


@cache
def assignments(shape):
    """Enumerate each ordered allocation of labelled boxes exactly once."""
    counts = list(shape)

    def build(prefix):
        if len(prefix) == sum(shape):
            yield prefix
        else:
            for j, c in enumerate(counts):
                if c:
                    counts[j] -= 1
                    yield from build(prefix+(j,))
                    counts[j] += 1

    return tuple(build(()))


def check_collisions(n, L, edges, stats):
    # Internal squared differences specialize to -2*eta_i*eta_j.
    # Keep the support of the one possible square-free monomial.
    for group in combinations(range(n), L+1):
        mask = sum(1 << i for i in group)
        seen = 0
        for i, j, power in edges:
            pair = (1 << i) | (1 << j)
            if mask & pair == pair:
                if power >= 4 or pair & seen:
                    break
                seen |= pair
        else:
            raise AssertionError(('nonzero internal product', group))
        stats['collisions'] += 1


def check_incidence(shape, L, shapes, columns, edges, stats):
    expected = {(i, j): 2*(b+max(0, a+b-L))
                for i, a in enumerate(shape) for j, b in enumerate(shape) if i < j}
    survived = 0
    for mu in shapes:
        if mu < shape:
            continue
        stats['assignments'] += len(assignments(mu))
        for row in assignments(mu):
            if any(row[i] == row[j] for i, j, _ in edges):
                continue
            assert mu == shape, (shape, L, mu, row)
            powers = Counter()
            for i, j, power in edges:
                a, b = row[i], row[j]
                powers[(a, b) if a < b else (b, a)] += power
            assert powers == expected, (shape, L, row, powers)
            # Coefficients of all column power sums, independently of degree.
            for j, size in enumerate(shape):
                assert sorted(c for c, r in zip(columns, row) if r == j) == list(range(1, size+1))
            survived += 1
    count = survived*prod(factorial(a) for a in shape)
    assert count == normalization(shape, L), (shape, L, count)
    stats['survivors'] += survived
    stats['permutations'] += count
    stats['shapes'] += 1


def specimen(sizes, moment):
    """One polynomial with terms of degrees zero, two and three."""
    return 1 + sum((a+1+(a+2)*moment(a, 1))*moment(a, 2)
                   for a in sorted(set(sizes)))


def unsymmetrized(xs, shape, L, mirror=True, center=True, subtract=True):
    cols, edges = diagram(shape, L, mirror)
    mean = sum(xs)/len(xs) if center else 0
    graph = prod((xs[i]-xs[j])**k for i, j, k in edges)

    def moment(a, k):
        return sum((int(c == a)-int(subtract and c == a+1))*(x-mean)**k
                   for x, c in zip(xs, cols))

    return graph*specimen(shape, moment)


def restrict(poly, xs, shape):
    return poly.compose(*(xs[i] for i, size in enumerate(shape) for _ in range(size)))


def target(xs, shape, L):
    mean = sum(a*x for a, x in zip(shape, xs))/sum(shape)
    B = prod((xs[i]-xs[j])**(2*(b+max(0, a+b-L)))
             for i, a in enumerate(shape) for j, b in enumerate(shape) if i < j)

    def moment(a, k):
        return sum((x-mean)**k for size, x in zip(shape, xs) if size == a)

    return B*specimen(shape, moment)


def symmetrize(poly, xs, count):
    return sum(poly.compose(*perm) for perm in permutations(xs))/count


def translation_derivative(poly, n):
    return sum(poly.derivative(i) for i in range(n))


def symmetric(poly, xs):
    for i in range(len(xs)-1):
        swapped = list(xs)
        swapped[i], swapped[i+1] = swapped[i+1], swapped[i]
        if poly.compose(*swapped) != poly:
            return False
    return True


def zero_jet(poly, L):
    # For a translation invariant symmetric polynomial test the first L+1
    # variables at zero modulo the ideals of their individual squares.
    return all(max(m[:L+1]) >= 2 for m in poly.monoms())


def check_expansion(xs, shape, L, shapes, stats):
    poly = symmetrize(unsymmetrized(xs, shape, L), xs, normalization(shape, L))
    assert symmetric(poly, xs)
    assert not translation_derivative(poly, len(xs))
    if L < len(xs):
        assert zero_jet(poly, L)
        stats['jets'] += 1
    for mu in shapes:
        if mu > shape:
            assert not restrict(poly, xs, mu)
            stats['earlier'] += 1
    wanted = target(xs, shape, L)
    assert wanted and restrict(poly, xs, shape) == wanted
    stats['polynomials'] += 1


def controls():
    shape, L = (2, 1), 2
    xs = fmpq_mpoly_ctx.get(('x', 'y', 'z')).gens()
    N = normalization(shape, L)
    wanted = target(xs, shape, L)
    raw = unsymmetrized(xs, shape, L)

    def altered(**kw):
        return symmetrize(unsymmetrized(xs, shape, L, **kw), xs, N)

    assert not symmetric(raw, xs)
    assert not zero_jet(altered(mirror=False), L)
    assert translation_derivative(altered(center=False), len(xs))
    assert restrict(altered(subtract=False), xs, shape) != wanted
    assert restrict(symmetrize(raw, xs, N+1), xs, shape) != wanted


if __name__ == '__main__':
    stats = Counter()
    for n in range(1, 10):
        shapes = list(partitions(n, n))
        if n <= 4:
            xs = fmpq_mpoly_ctx.get(tuple('x%d' % i for i in range(n))).gens()
        for L in range(1, n+1):
            for shape in shapes:
                if shape[0] > L:
                    continue
                cols, edges = diagram(shape, L)
                check_collisions(n, L, edges, stats)
                if n <= 7:
                    check_incidence(shape, L, shapes, cols, edges, stats)
                if n <= 4:
                    check_expansion(xs, shape, L, shapes, stats)
    controls()
    print('1<=L<=M, largest part <= L')
    print('M<=9, square-zero subsets', stats['collisions'])
    print('M<=7, shapes with parameters', stats['shapes'], 'block assignments', stats['assignments'])
    print('Surviving assignments', stats['survivors'], 'labelled permutations', stats['permutations'])
    print('M<=4, rational polynomial lifts', stats['polynomials'],
          'square-zero tests', stats['jets'], 'earlier evaluations', stats['earlier'])
    print('Negative controls detected 5/5: symmetrization, mirror, center, subtraction, normalization')
    print('PASS reflected columns, block factors, power sums and right inverse')
