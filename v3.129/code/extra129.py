"""Check all interpolation nodes at two primes outside the reconstruction."""
import limit
from flint import fmpz, nmod_mat, nmod_poly
from rotation129 import matrix, minor, bounds, stored


def compare(A, f, L, p):
    # Evaluate each distinct entry once per node. FLINT computes the determinants
    # directly, with no C++ helper, interpolation or Chinese remainder lift.
    entries = [tuple(map(int, a.coeffs())) for row in A for a in row]
    index = {a: i for i, a in enumerate(dict.fromkeys(entries))}
    positions = [index[a] for a in entries]
    polys = [nmod_poly(list(a), p) for a in index]
    expected = nmod_poly(list(map(int, f.coeffs())), p)
    for t in range(L + 1):
        values = [int(g(t)) for g in polys]
        B = nmod_mat(84, 84, [values[j] for j in positions], p)
        assert B.det() == expected(t), (p, t)
    return L + 1


if __name__ == '__main__':
    M = matrix()
    total = 0
    for i, degree_bound in enumerate((1660, 1654)):
        A, f = minor(M, i), stored(i)
        L, _ = bounds(A)
        assert len(A) == 84 and all(len(row) == 84 for row in A)
        assert f.degree() <= L == degree_bound
        for p in (1000000007, 1000000009):
            assert p > 2**28 and fmpz(p).is_prime()
            count = compare(A, f, L, p)
            print('Minor', i, 'prime', p, 'matched nodes', count, flush=True)
            total += count
    assert total == 6632
    print('All', total, 'modular comparisons passed.')
