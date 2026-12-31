#!/usr/bin/env python3
"""Exact checks for the quartic pencil and its boundary case."""
import limit
from itertools import combinations, combinations_with_replacement
from math import prod
from flint import fmpz_mat, fmpz_mpoly_ctx


C = fmpz_mpoly_ctx.get(('x', 'y', 'z', 'h'))
x, y, z, h = C.gens()
s, p, r = x+y+z, x*y+y*z+z*x, x*y*z
Q = 5*h**2 - 5*s**2 + 16*p
F = 32*p**2 + p*Q - 100*s*r
K16 = 16*F - 3*Q**2


def pencil():
    points = [tuple(int(i == j) + int(a == 0) for j in range(3)) + (a,)
              for a in (0, -1, 1) for i in range(3)]
    mon = [prod(m) for m in combinations_with_replacement(C.gens(), 4)]
    grad = fmpz_mat([[m.derivative(i)(*point) for m in mon]
                     for point in points for i in range(4)])
    coefs = fmpz_mat([[G[m.monoms()[0]] for G in (F, Q**2)] for m in mon])
    assert (grad.nrows(), grad.ncols(), grad.rank()) == (36, 35, 33)
    assert coefs.rank() == 2 and not any((grad*coefs).entries())
    print('Quartic gradient matrix: 36 by 35, rank 33. Kernel basis: F, Q^2.')

    # Clear the denominator before taking the cubic discriminant.
    t, u = x, y
    cubic = 25*(u**3-u**2+t*u) - 8*t**2
    assert cubic.discriminant('y') == -625*t**2*(16*t-5)*(108*t-35)
    print('Cubic discriminant at s=1, p=t, r=8t^2/25 verified.')


def identities():
    D = [(s-2*w)**2-h**2 for w in (x, y, z)]
    assert K16 == 25*(sum(v**2 for v in D)
                      - 2*sum(v*w for v, w in combinations(D, 2)))
    roots = (s-4*x, s-4*y, s-4*z, s)
    f = prod(h-w for w in roots)
    assert K16 == -25*(h*f.derivative('h')-f)
    J = -3*h**2 + 3*x**2 + 2*x*(y+z) + 3*y**2 - 10*y*z + 3*z**2
    assert K16-400*x**2*(y-z)**2 == -25*D[0]*J
    zero = C.constant(0)
    for sign in (-1, 1):
        H = sign*(x-y-z)
        assert J.compose(x, y, z, H) == 8*x*(y+z)-16*y*z
        assert J.compose(zero, y, z, H.subs({'x': 0})) == -16*y*z
        assert J.compose(x, y, y, H.compose(x, y, y, h)) == 16*y*(x-y)
        assert Q.compose(zero, y, z, sign*(-y-z)) == 16*y*z
        assert Q.compose(x, zero, zero, sign*x) == 0
        assert K16.compose(x, y, z, sign*(3*x-y-z)) == -1600*x*(x-y)*(x-z)*(3*x-y-z)
    assert K16.compose(x, y, z, zero) == -25*s*(4*x-s)*(4*y-s)*(4*z-s)
    assert K16.compose(zero, y, z, h) == 25*((y+z)**2-h**2)*(3*h**2-3*(y+z)**2+16*y*z)
    print('Heron identity, quartic product, K factorization and plane restrictions verified.')


def boundary_jet():
    # Taylor expansion at (0,b,-b,0). The letters X, S, H are first derivatives.
    A = fmpz_mpoly_ctx.get(('t', 'b', 'X', 'Y', 'S', 'H'))
    t, b, X, Y, S, H = A.gens()
    jet = K16.compose(t*X, b+t*Y, -b+t*(S-X-Y), t*H)
    assert (jet-400*b**2*t**2*(H**2-S*(S-4*X))) % (t**3) == 0
    m, n = X, Y
    assert (2-m-n)*(-2-m-n)-(m-n)**2 == 4*(m*n-1)
    print('Second-order expansion at x=s=h=0 and derivative relation verified.')


def elimination():
    # X,Y,Z are the i-th factors; W,U,V are the j,k products in the same order.
    # A,B denote alpha and alpha-prime, b,d denote beta and beta-prime.
    C1 = fmpz_mpoly_ctx.get(('X', 'Y', 'Z', 'W', 'U', 'V', 'n', 'A', 'B',
                             'b', 'd', 'k', 'l', 'c'))
    X, Y, Z, W, U, V, n, A, B, b, d, k, l, c = C1.gens()
    delta = k*Y*U-l*Z*V-2*c*X*W
    eU, eV = U+B*X*Y-d*W, V+A*X*Z-b*W
    fU, fV = 2*(U-B*X*Y)-l*Z*n, 2*(V-A*X*Z)-k*Y*n
    eq1 = 4*c*X-k*d*Y+l*b*Z
    eq2 = 2*c*W-k*B*Y**2+l*A*Z**2
    assert 2*X*eq2 == k*Y*fU-l*Z*fV-2*delta
    assert W*eq1 == k*Y*eU-l*Z*eV-delta+X*eq2
    print('Polynomial elimination identities for 4c X_i and 2c X_j X_k verified.')


def axes():
    a, d, R, u = C.gens()
    v = R**2-u**2
    # The other two axes have values (-u +/- sqrt(3)*sqrt(v))/2.
    assert (2*R-a*u)**2-3*a**2*v == (4-3*a**2)*R**2-4*a*R*u+4*a**2*u**2
    # Clear the first column by multiplying it by four.
    A, B, C0 = 4-3*a**2, -a, a**2
    D, E, G = 4-3*d**2, -d, d**2
    H, I, J = 4, a+d, a*d
    det4 = A*(E*J-G*I)-B*(D*J-G*H)+C0*(D*I-E*H)
    assert det4 == (a-d)*(3*a**2*d**2+4*a**2+16*a*d+4*d**2)
    print('Equilateral-axis product and coefficient determinant verified.')


if __name__ == '__main__':
    pencil()
    identities()
    boundary_jet()
    elimination()
    axes()
