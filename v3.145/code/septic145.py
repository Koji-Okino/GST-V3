#!/usr/bin/env python3
import limit
from itertools import combinations, combinations_with_replacement
from math import prod
from flint import fmpz_mat, fmpz_poly

if not __debug__:
    raise RuntimeError('Enable assertions.')


def marks():
    T = fmpz_mat([[int(i != j) for j in range(3)] + [-1] for i in range(3)]
                 + [[0,0,0,1]])
    assert T.det() == 2
    P = []
    for h in (0,-1,1):
        for i in range(3):
            # p_jk, -p_i4, -p_i5 after subtracting the fifth value.
            B = ({0,1,2}-{i} if h == 0 else {i,3 if h == -1 else 4})
            v = [int(k in B)-int(4 in B) for k in range(4)]
            u = (T*fmpz_mat([[a] for a in v])).entries()
            p = [int(k == i)+int(h == 0) for k in range(3)] + [h]
            assert p == [int(a if not h else -a) for a in u]
            P.append(p)
    mon = list(combinations_with_replacement(range(4),2))
    E = fmpz_mat([[p[i]*p[j] for i,j in mon] for p in P])
    Q = fmpz_mat([[-5,3,3,0],[3,-5,3,0],[3,3,-5,0],[0,0,0,5]])
    coef = fmpz_mat([[(1 if i == j else 2)*Q[i,j]] for i,j in mon])
    assert E.rank() == 9 and not any((E*coef).entries())
    assert Q.rank() == 4 and Q.det() == 320
    print('Coordinate determinant 2. Nine marks. Quadratic evaluation rank 9.')
    print('Quadric matrix rank 4 and determinant 320.')
    return P


def check(P, exponent):
    x = fmpz_poly([0,1])
    C = [(x-i)**2+i**exponent+1 for i in range(1,10)]
    pairs = list(combinations(range(9),2))
    wedges = list(combinations(range(4),2))
    assert all(c.degree() == 2 and c[2] == 1 and c[1]**2 < 4*c[0] for c in C)
    assert all(C[i].gcd(C[j]) == 1 for i,j in pairs)
    D = prod(C)
    M = [[a*(D//C[i]) for a in p] for i,p in enumerate(P)]
    cols = []
    for i,j in pairs:
        H = D//(C[i]*C[j])
        col = []
        for u,v in wedges:
            k = (P[i][u]*P[j][v]-P[i][v]*P[j][u])*H
            assert M[i][u]*M[j][v]-M[i][v]*M[j][u] == D*k
            col.extend(k[r] for r in range(15))
        cols.append(col)
    K = fmpz_mat(cols).transpose()
    assert (K.nrows(),K.ncols()) == (90,36)
    rank = K.rank()
    assert rank == {3:36,1:35}[exponent]
    print('C_i=(t-i)^2+i^%d+1 for i=1,...,9. Positive, monic, pairwise coprime.' % exponent)
    print('Exterior identity on all 36 basis pairs and six coordinates.')
    print('Matrix K:',K.nrows(),'by',K.ncols(),'rank',rank)
    if exponent == 1:
        H,r = K.nullspace()
        assert r == 1 and not any((K*H).entries())
        alternating = fmpz_mat(9,9)
        for k,(i,j) in enumerate(pairs):
            alternating[i,j] = H[k,0]
            alternating[j,i] = -H[k,0]
        assert alternating.rank() == 4
        print('The kernel line has alternating rank 4.')


if __name__ == '__main__':
    points = marks()
    for power in (3,1):
        check(points,power)
