"""Exclude all ten profiles with a weight of four by a plane projection.

Only the Python standard library is needed.  Accept a path to profiles141.txt
or use the copy in the sibling data directory.
"""
import limit
from collections import Counter
from fractions import Fraction
from hashlib import sha256
from itertools import combinations, permutations
from pathlib import Path
import sys

if not __debug__:
    raise RuntimeError("Use Python without optimization.")
ROOT = Path(__file__).resolve().parents[1]
LABELS = range(5)
BLOCKS = tuple((i,) for i in LABELS) + tuple(combinations(LABELS, 2))
POINTS = ((0, 0, 1), (0, 1, -1), (0, 1, 0), (0, 1, 1), (1, 0, -1),
          (1, 0, 0), (1, 0, 1), (1, 1, -1), (1, 1, 0), (1, 1, 1))
TARGET = (0, 2, 2, 1, 2, 2, 1, 1, 1, 2)


def image(block):
    a, b, c, d, e = [int(i in block) for i in LABELS]
    q = (a - c, b - c, d - e)
    if not any(q):
        return None
    return q if next(x for x in q if x) > 0 else tuple(-x for x in q)


IMAGES = tuple(map(image, BLOCKS))
assert IMAGES[-1] is None and tuple(sorted(set(IMAGES[:-1]))) == POINTS


def normalized(w):
    # A permutation lists the old labels in the order of their new indices.
    center = BLOCKS[w.index(4)]
    assert w.count(4) == 1 and len(center) == 2
    for a in permutations(sorted(set(LABELS) - set(center))):
        for b in permutations(center):
            p = a + b
            v = tuple(w[BLOCKS.index(tuple(sorted(p[i] for i in s)))] for s in BLOCKS)
            m = tuple(sum(u for u, q in zip(v, IMAGES) if q == z) for z in POINTS)
            if m == TARGET:
                assert v[-1] == 4 and sum(m) == 14
                return ''.join(str(i + 1) for i in p), ''.join(map(str, v))
    raise AssertionError(w)


def rank(matrix, absolute_determinant=None):
    a = [list(map(Fraction, row)) for row in matrix]
    r = 0
    product = Fraction(1)
    for j in range(len(a[0])):
        k = next((k for k in range(r, len(a)) if a[k][j]), None)
        if k is None:
            continue
        a[r], a[k] = a[k], a[r]
        product *= a[r][j]
        for k in range(r + 1, len(a)):
            if a[k][j]:
                s = a[k][j] / a[r][j]
                a[k] = [x - s*y for x, y in zip(a[k], a[r])]
        r += 1
    if absolute_determinant is not None:
        assert r == len(a) == len(a[0])
        assert abs(product) == absolute_determinant
    return r


POWERS = [(a, b, 5 - a - b) for a in range(6) for b in range(6-a)]


def evaluate(powers, q, derivative):
    value = 1
    for i, (e, x) in enumerate(zip(powers, q)):
        if derivative == i:
            if e == 0:
                return 0
            value *= e
            e -= 1
        value *= x**e
    return value


def multiply(f, g):
    h = Counter()
    for a, u in f.items():
        for b, v in g.items():
            k = tuple(i+j for i, j in zip(a, b))
            assert k in POWERS
            h[k] += u*v
    return [h[k] for k in POWERS]


def main(path):
    raw = path.read_bytes()
    assert sha256(raw).hexdigest() == (
        'ddd21cd557fc1a17ca68112d910513f235fdd49b96a0515d029d34f2f5180d4b')
    rows = raw.decode('ascii').splitlines()
    assert len(rows) == 978 and Counter(map(max, rows)) == {'2': 274, '3': 694, '4': 10}
    keep=[s for s in rows if '4' not in s]
    assert (ROOT/'data'/'profiles142.txt').read_text('ascii').splitlines()==keep and len(keep)==968
    assert [s for s in keep if all(int(c)%2==0 for c in s)]==['000002222222220']
    print('Profiles checked: 978. Weight-four rows with relabelling and normalized profile:')
    for row in rows:
        if '4' in row:
            print(row, *normalized(tuple(map(int, row))))
    print('Common projected multiplicities:', TARGET)
    # A double point imposes all three first partials of a homogeneous quintic.
    # Euler's identity then also gives value zero.
    A = [[evaluate(k, q, j) for k in POWERS]
         for q, m in zip(POINTS, TARGET)
         for j in (range(3) if m == 2 else ([None] if m else []))]
    assert len(A) == rank(A) == 19 and len(POWERS) == 21
    minor = [[v for v, k in zip(r, POWERS) if k not in {(0, 0, 5), (1, 2, 2)}] for r in A]
    assert rank(minor, absolute_determinant=200000) == 19
    C = {(1, 1, 0): 3, (1, 0, 1): -1, (0, 1, 1): -1, (0, 0, 2): -1}
    U = {(2, 0, 1): 1, (1, 1, 1): -1, (0, 2, 1): 1, (0, 0, 3): -1}
    V = {(2, 1, 0): 3, (2, 0, 1): 1, (1, 2, 0): -3, (1, 1, 1): -1,
         (0, 2, 1): 1, (0, 0, 3): -1}
    basis = [multiply(C, U), multiply(C, V)]
    assert rank(basis) == 2
    assert all(sum(x*y for x, y in zip(r, b)) == 0 for r in A for b in basis)
    assert sum(v*evaluate(k, (0, 1, 1), None) for k, v in C.items()) == -2
    print('Quintic system: 19 by 21, rank 19. The two conic multiples span the kernel.')
    print('C(0,1,1) = -2. Excluded 10 profiles. Remaining after this test: 968.')


if __name__ == '__main__':
    assert len(sys.argv) <= 2
    main(Path(sys.argv[1]) if len(sys.argv) == 2 else ROOT / 'data' / 'profiles141.txt')
