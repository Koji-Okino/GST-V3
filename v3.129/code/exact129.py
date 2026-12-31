"""Reconstruct both determinants over ZZ using centered nodes and finite differences."""
import limit
import argparse
from concurrent.futures import ProcessPoolExecutor
from flint import fmpz_mat, fmpz_poly
from rotation129 import matrix, minor, stored


def setup(coeffs):
    global entries
    entries = [[fmpz_poly(c) for c in row] for row in coeffs]


def evaluate(t):
    return fmpz_mat([[g(t) for g in row] for row in entries]).det()


def reconstruct(values, left):
    # The kth forward difference at left is k! times the Newton coefficient.
    # Fold the Newton series backwards to return the ordinary power coefficients.
    coeffs = []
    fact = 1
    while values:
        fact *= max(1, len(coeffs))
        q, rem = divmod(values[0], fact)
        assert rem == 0
        coeffs.append(q)
        values = [b-a for a, b in zip(values, values[1:])]
    result = fmpz_poly()
    for k in reversed(range(len(coeffs))):
        result = result * fmpz_poly([-left-k, 1]) + coeffs[k]
    return result


if __name__ == '__main__':
    parser = argparse.ArgumentParser()
    parser.add_argument('--jobs', type=int, default=1)
    opt = parser.parse_args()
    M = matrix()
    for i in range(2):
        A = minor(M, i)
        L = sum(max(row[j].degree() for row in A) for j in range(84))
        left = -(L//2)
        points = range(left, left+L+1)
        # Plain coefficients can be serialized on platforms using spawn.
        coeffs = [[list(map(int, f.coeffs())) for f in row] for row in A]
        if opt.jobs == 1:
            setup(coeffs)
            values = list(map(evaluate, points))
        else:
            with ProcessPoolExecutor(max_workers=opt.jobs, initializer=setup, initargs=(coeffs,)) as pool:
                values = list(pool.map(evaluate, points, chunksize=6))
        result = reconstruct(values, left)
        assert result == stored(i)
        print('Minor', i, 'exact integer nodes', len(points), 'from', points[0], 'to', points[-1],
              'degree', result.degree(), 'all coefficients verified.', flush=True)
