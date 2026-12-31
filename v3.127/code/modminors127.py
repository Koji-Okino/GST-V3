"""Evaluate the two minors of (28) at all interpolation nodes in two prime fields."""
import limit
from flint import fmpz, nmod_mat, nmod_poly
from anti127 import minor, stored


def check(i, prime, bound):
    matrix = minor(i)
    assert fmpz(prime).is_prime() and prime > bound
    assert sum(max(f.degree() for f in col) for col in zip(*matrix)) == bound
    # Store only nonzero matrix entries, each reduced before evaluation.
    def reduce_poly(f):
        return nmod_poly([int(c) % prime for c in f.coeffs()], prime)

    entries = [(84*a+b, reduce_poly(f)) for a, row in enumerate(matrix)
               for b, f in enumerate(row) if f]
    expected = reduce_poly(stored(i))
    assert expected.degree() <= bound
    values = [0]*(84*84)
    for j in range(bound+1):
        for k, f in entries:
            values[k] = int(f(j))
        det = nmod_mat(84, 84, values, prime).det()
        assert int(det) == int(expected(j)), (i, prime, j)
    print('Minor', i, 'prime', prime, 'matched at', bound+1, 'nodes.')
    return bound+1


if __name__ == '__main__':
    count = sum(check(i, p, b) for p in (1000000007, 998244353)
                for i,b in enumerate((791, 852)))
    assert count == 3290
    print('Verified', count, 'modular determinant evaluations.')
