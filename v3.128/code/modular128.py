"""Compare all four stored determinants in two additional prime fields.

The polynomial matrices and stored coefficients are shared with the main
calculation. This check uses negative nodes, modular entries, and nmod_mat
instead of the integer determinant and the C++ elimination program.
"""
import limit
from flint import fmpz, nmod_mat, nmod_poly
import pq128 as pq
import isotropic128 as iso


def polynomial(f, p):
    return nmod_poly([int(t % p) for t in f.coeffs()], p)


def verify(A, target, degree, p):
    # Deduplicate the repeated entries only to reduce evaluation time.
    n = len(A)
    assert all(len(row) == n for row in A)
    ids, polys, where = {}, [], []
    for row in A:
        for f in row:
            key = tuple(map(int, f.coeffs()))
            if key not in ids:
                ids[key] = len(polys)
                polys.append(f)
            where.append(ids[key])
    assert degree+1 < p and target.degree() <= degree
    for j in range(1, degree+2):
        t = p-j
        values = [int(f(t)) for f in polys]
        M = nmod_mat(n, n, [values[i] for i in where], p)
        assert M.det() == target(t), (n, degree, p, j)
    return degree+1


def check(p, M, G):
    assert fmpz(p).is_prime() and p % 4 == 1
    root = next(i for i in range(1, p) if i*i % p == p-1)
    count = 0
    for index in (0, 1):
        A, degree = pq.minor(M, index)
        B = [[polynomial(f, p) for f in row] for row in A]
        count += verify(B, polynomial(pq.stored(index), p), degree, p)
    assert count == 2212
    print('Prime', p, 'integer determinant evaluations', count)
    count = 0
    for index in (0, 1):
        A = iso.minor(G, index)
        degree, _ = iso.bounds(A)
        f, g = [polynomial(h, p) for h in iso.stored(index)]
        for b in (root, p-root):
            B = [[polynomial(s, p)+b*polynomial(t, p) for s,t in row] for row in A]
            count += verify(B, f+b*g, degree, p)
    assert count == 5858
    print('Prime', p, 'Gaussian determinant evaluations', count, 'using both roots.')


if __name__ == '__main__':
    M, G = pq.matrix(), iso.matrix()
    for prime in (10009, 65537):
        check(prime, M, G)
    print('All 16140 modular evaluations agree with the stored coefficients.')
