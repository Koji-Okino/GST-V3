"""Exact polynomial checks for sextic rows and the two fixed tangent ratios.

Run with Python assertions enabled. Only SymPy and the local resource limit
are used. The proof supplies the split conditions, coprimality and signs.
"""
import limit
from itertools import combinations

from sympy import Matrix, expand, symbols


def same(left, right=0):
    assert expand(left - right) == 0, (left, right)


def fixed_marks():
    # At a fixed mark with parameter q, F=c*e+q*U. The following rows
    # express F, F', delta F in the formal list e, U, U', delta U.
    q, c, cp, dc = symbols('q c cp dc')
    rows = Matrix([[c, q, 0, 0], [cp, 1, q, 0], [dc, 0, 0, q]])
    minors = [expand(rows[:, j].det()) for j in combinations(range(4), 3)]
    assert all(m.coeff(q, 0) == 0 for m in minors)
    assert [m.coeff(q, 1) for m in minors] == [0, c, 0, 0]
    same(minors[-1], q**3)  # last column e leaves just this minor up to sign

    # In the second moment, R.e is divisible by q^2. The only linear
    # contribution comes from 2*c*e*U, with entrywise multiplication.
    U = Matrix([*symbols('U1:5'), 0])
    T = Matrix([*symbols('T1:5'), 0])  # T = delta U
    ones = Matrix.ones(5, 1)
    for p, r, i, j in [(1, 3, 2, 4), (2, 4, 1, 3)]:
        e = Matrix([int(k in (p, r)) for k in range(1, 6)])
        F = c*e + q*U
        square = F.multiply_elementwise(F)
        eU = e.multiply_elementwise(U)
        assert (square - c**2*e - 2*c*q*eU - q**2*U.multiply_elementwise(U)).expand().is_zero_matrix
        # Move the pair to the first two rows. The row permutation
        # changes only the sign, irrelevant to vanishing.
        order = [p-1, r-1, i-1, j-1, 4]
        determinant = Matrix.hstack(ones, e, U, T, eU)[order, :].det()
        tangent = U[i-1]*T[j-1] - U[j-1]*T[i-1]
        same(determinant, (U[r-1] - U[p-1])*tangent)
        same(determinant.subs(T[i-1], U[i-1]*T[j-1]/U[j-1]))
    print('G and K: fixed tangent implies vanishing of the local second moment quotient.')


def products():
    pairs = dict(zip('FGHIJKLMNO', combinations(range(1, 6), 2)))
    full = set(range(1, 6))
    blocks = {n: full-set(pair) if 5 in pair else set(pair) for n, pair in pairs.items()}
    W = [''.join(n for n, E in blocks.items() if i in E) for i in (1, 2, 3, 4)]
    D = [''.join(n for n, E in blocks.items() if len(E-{i}) == 2) for i in (3, 4)]
    assert W == ['FGHLNO', 'FIJKNO', 'GIJLMO', 'HIKLMN']
    assert D == ['FHIKLO', 'FGIJLN']
    degrees = [sum(1 if n in 'GKM' else 2 for n in f) for f in W+D]
    assert degrees == [11, 11, 10, 10, 11, 11]
    d = symbols('d')
    values = [0, 0, 1, 1, 0]
    assert [d*(values[i]-1) for i in (0, 1)] == [-d, -d]
    assert [d*(sum(values)-values[i]-2) for i in (2, 3)] == [-d, -d]
    print('Ten pair splits: six product lists, degrees 11 11 10 10 11 11 and common slope verified.')


def identities():
    A, B, F, G, H, I, J, K, L, N, O = symbols('A B F G H I J K L N O')
    u, v, r, s, lam, beta, alpha = symbols('u v r s lam beta alpha')
    x, y, z, w = symbols('x y z w')
    W1, W2 = beta*x-alpha, beta*y-alpha
    D3, D4 = beta*(x+y+w)-2*alpha, beta*(x+y+z)-2*alpha
    same(D3-D4, -beta*(z-w))
    same(W1-W2, beta*(x-y))
    same(D3-W1-W2, beta*w)
    same(D4-W1-W2, beta*z)

    W1, W2 = -u*F*G*H*L*N*O, -v*F*I*J*K*N*O
    D3, D4 = -r*F*H*I*K*L*O, -s*F*G*I*J*L*N
    same(D3-D4+beta*lam*A*B*F*I*L, -F*I*L*(r*H*K*O-s*G*J*N-lam*beta*A*B))
    same(W1-W2, F*N*O*(v*I*J*K-u*G*H*L))
    same((D3-W1-W2).subs(G, 0), -F*I*K*O*(r*H*L-v*J*N))
    same((D4-W1-W2).subs(K, 0), -F*G*L*N*(s*I*J-u*H*O))
    # At G, respectively K, beta=0 forces r=0, respectively s=0.
    rhs = r*H*K*O-s*G*J*N
    same(rhs.subs({G: 0, K: -1}), -r*H*O)
    same(rhs.subs({G: 1, K: 0}), -s*J*N)
    print('Differences of the four products and the endpoint ratios C and C-prime verified.')


def leading_terms():
    # q=1/t. Only the constant and linear terms of the reversed forms
    # are needed, so the lower coefficients can be dropped.
    q, a, b, h, i, j, ell, n, o = symbols('q a b h i j ell n o')
    A, B, G, K = 1-a*q, 1-b*q, 1, 1-q
    H, I, J, L, N, O = (1+q*e for e in (h, i, j, ell, n, o))
    d, u0, v0, r0, s0 = symbols('d u0 v0 r0 s0')
    u, v, r, s = (d+q*e for e in (u0, v0, r0, s0))
    D = n-o
    lam = expand(H*K*N-G*J*O).coeff(q, 1)
    same(lam, h-j-1+D)
    # x-y = HJ(AIO-BLN) - lambda ABFIL. Its degree-nine term vanishes.
    delta8 = expand(H*J*(A*I*O-B*L*N)).coeff(q, 1)-lam
    same(delta8, i-ell+b-a-D-lam)
    same(expand(r*H*K*O-s*G*J*N).coeff(q, 1)-lam*d, r0-s0-2*d*D)
    same(expand(v*I*J*K-u*G*H*L).coeff(q, 1)-d*delta8, v0-u0-d*(2+b-a-2*D))
    print('Leading coefficients: r-s=2dD and v-u=d(2+b-a-2D).')


def vanishing_tests():
    t, a, b, D, C, Cp, H, O, J, N = symbols('t a b D C Cp H O J N')
    U, zeta = b-a, 2*D-1
    E = 2+U-2*D
    # If d=0 and either endpoint vanishes then r=s=u=v=0, since
    # r=s, u=v and C,Cp are nonzero. Otherwise normalize d=1.
    for endpoint in (0, 1):
        if endpoint == 0:
            r, s, v, u = t, t-2*D, t, t-E
            same((s-Cp*u).subs(t, 1), Cp*(U-zeta)-zeta)
            same((r-C*v).subs(t, 0))
            factor, row = a, [a-1, -(a-2*D)]
        else:
            s, r, u, v = t-1, t-1+2*D, t-1, t-1+E
            same((r-C*v).subs(t, 0), zeta-C*(U-zeta))
            same((s-Cp*u).subs(t, 1))
            factor, row = a-1, [a+2*D-1, -a]
        same(r-s, 2*D)
        same(v-u, E)
        test = (r*H*(t-1)*O - s*t*J*N).subs(t, a)
        same(test, factor*(row[0]*H*O + row[1]*J*N))
        if endpoint == 0:
            rows = [row]
        else:
            rows.append(row)
    same(Matrix(rows).det(), 2*D*(1-2*D))
    print('Both normalized endpoint tests at a and determinant 2D(1-2D) verified.')


if __name__ == '__main__':
    fixed_marks()
    products()
    identities()
    leading_terms()
    vanishing_tests()
