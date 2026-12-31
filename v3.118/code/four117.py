"""Residual intersection on the four-plane after the third quadric.

The first three quadratic cuts e,v,w and the last cut u are a witness.
Simple intersections persist when the quadrics are recombined. No order
bound is inferred from the sample. All ten rows and all ten directional
derivatives vanish identically on the four-plane.
"""
import limit
from sympy import Matrix, Poly, QQ, cancel, symbols
from plane115 import (R, T, z, U, V, A, B, O, J, H, F, N, X, Y, lam,
                      p0, q0, openchart, vanishes)


def check():
    center = {A: 0, B: 0, N: 0, O: 0, R: 0, T: 0, U: 0, V: 0, z: 0}
    def d(g):
        return g.diff(A)+g.diff(B)
    def d2(g):
        return d(d(g))/2
    assert vanishes([v.xreplace(center) for g in openchart for v in (g, d(g))])
    assert vanishes([lam.xreplace(center)-H+J, p0.xreplace(center)-J-F,
                     q0.xreplace(center)-H-F])
    print('Four-plane: ten equations and ten directional derivatives verified.')
    rows = [openchart[k] for k in (0, 1, 2, 5, 6, 7, 8, 9)]
    cols = [B, N, O, R, T, U, V, z]
    u = openchart[4]
    x = symbols('x')
    sample = center | {F: 1, H: x, J: 3+5*x, X: 7+11*x, Y: 13+17*x}

    def poly(t):
        return Poly(cancel(t), x, domain=QQ)
    M = Matrix(rows).jacobian(cols).xreplace(sample)
    m = M.det(method='domain-ge')
    assert m != 0
    # Cramer's rule for the coefficients of a^2. Work with m*v2.
    rhs = -Matrix([d2(g) for g in rows]).xreplace(sample)
    def entry(i):
        mtx = M.copy()
        mtx[:, i] = rhs
        return mtx.det(method='domain-ge')
    correction = Matrix([entry(i) for i in range(8)])
    assert vanishes(M*correction-m*rhs)
    mr, mp = correction[3], correction[4]
    # On X1=0, the coefficient of a^4 in X2, multiplied by m^2.
    Xs, Ys, delta = sample[X], sample[Y], sample[H]-sample[J]
    G = p0.xreplace(sample)*mp**2+Xs/Ys*q0.xreplace(sample)*mr**2
    # Coefficient of a^2 in u, multiplied by m.
    grad = Matrix([u]).jacobian(cols).xreplace(sample)
    C = m*d2(u).xreplace(sample)+(grad*correction)[0]
    L = poly(G/(Xs*Ys**2*delta**4))
    assert L.degree() == 14 and L.LC() == 11881728000 and L.TC() == 35774388
    assert L.gcd(L.diff()).is_one
    for unit in (Xs, Ys, delta, m, C):
        assert L.gcd(poly(unit)).is_one
    print('Coefficients in descending order:', *L.all_coeffs())
    print('Fourteen simple points, all chart and determinant tests passed.')
    print('Residual threefold degree at least 14, weight 2, extra removal at least 28.')
    return 2*L.degree()


if __name__ == '__main__':
    check()
