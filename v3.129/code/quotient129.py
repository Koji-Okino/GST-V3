"""Verify the ten target identities in QQ[z]/(f) with no change of variable."""
import limit
from flint import fmpq_poly, fmpq_mat, nmod_mat, fmpz_poly
from rotation129 import matrix, rows, target, stored

P = 1000003


def residue(a):
    return int(a.p) * pow(int(a.q), -1, P) % P


def pivots(A):
    R, k = A.rref()
    return [next(i for i in range(R.ncols()) if R[j, i]) for j in range(k)]


def verify(A, T, f):
    m = f.degree()
    mod = fmpq_poly(f)
    z = fmpq_poly([0, 1])
    cache = {}

    def cell(p):
        key = tuple(p.coeffs())
        if key not in cache:
            a = fmpq_poly(p) % mod
            cache[key] = []
            for j in range(m):
                cache[key].append([a[i] for i in range(m)])
                a = (a*z) % mod
        return cache[key]

    def expand(row, j):
        return [v for entry in row for v in cell(entry)[j]]

    E = [expand(row, j) for row in A for j in range(m)]
    v = expand(T, 0)
    assert len(E) == 115*m and len(v) == 91*m
    Q = nmod_mat([[residue(a) for a in row] for row in E], P)
    I, J = pivots(Q.transpose()), pivots(Q)
    B = fmpq_mat([[E[i][j] for i in I] for j in J])
    b = fmpq_mat([[v[j]] for j in J])
    sol = B.solve(b)
    assert sol.transpose()*fmpq_mat([E[i] for i in I]) == fmpq_mat([v])
    return len(I), len(v)


if __name__ == '__main__':
    A = matrix()
    T = rows([target], 12)[0]
    gcd = stored(0).gcd(stored(1))
    assert gcd.degree() == 502
    factors = gcd.factor()[1]
    assert len(factors) == 11
    Z = fmpz_poly([0, 1])
    assert (Z, 269) in factors
    found = []
    for f, e in factors:
        if f != Z:
            k, n = verify(A, T, f)
            found.append((k, n, int(e)))
    expected = [(83,91,1), (166,182,1), (415,455,1), (164,182,2),
                (160,182,4), (158,182,8), (312,364,11), (308,364,13),
                (168,182,26), (62,91,49)]
    assert sorted(found) == sorted(expected)
    print("All ten factors verified in QQ[z]/(f), including 415 selected rows and 455 columns.")
