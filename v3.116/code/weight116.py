"""Recheck the local chart and the weight removed before (59).

Use x=0 for a new nonvanishing sample on each threefold. At x=+/-2i
we check the simple cut instead. residual116.py treats the full length
at these four planes. All calculations use exact arithmetic.
"""
import limit
from sympy import I as ii, Matrix, Rational, cancel, expand, gcd, symbols
from plane115 import (R, T, z, U, V, A, B, O, J, H, F, N, X, Y, lam,
                      p0, q0, openchart, cubics, vanishes)
from boundary113 import Zb, Sb


def closure():
    # On z=0 and lambda=1 use P,Q instead of a,b, then solve k1,k2.
    P, Q = symbols('P Q')
    ell, i = 2*R*(H-R), -2*T*(J-T)
    n = 1-H+J+O
    sub = {z: 0, N: n, U: i, V: ell,
           A: J+ell+F-2*O-P, B: H+i+F-2*n-Q}
    assert vanishes([g.xreplace(sub)-y for g, y in zip(
        [lam, p0, q0]+openchart[:4], [1, P, Q, 0, 0, R**2*Q, T**2*P])])
    for left in (R, Q):
        for right in (T, P):
            Z, S = [expand(g.xreplace(sub).xreplace({left: 0, right: 0}))
                    for g in (Zb, Sb)]
            assert Z != 0 and S != 0 and gcd(Z, S) == 1
    print('Closure at z=0, lambda=1: four coprime pairs verified.')


def check():
    closure()
    x = symbols('x')
    y = (3*x-4)/(x+3)
    common = {z: 0, R: 0, T: 0, U: 0, V: 0, F: 0}
    # The first nine rows of (55). Use the same last parameter s as (55).
    rows = openchart[:3]+openchart[4:]
    nine = cubics()
    witness = nine[7]+nine[8]
    charts = [(N, O, A, B, H, J), (O, N, B, A, J, H)]
    for k, (owner, s, fixed, other, zero, varying) in enumerate(charts):
        center = common | {owner: 1, s: 0, fixed: x, other: -2, zero: 0, varying: y}
        assert vanishes([g.xreplace(center) for g in openchart])
        C = cancel(witness.xreplace(center))
        assert cancel(C-(-1)**k*2*(x*x+4)/(x+3)) == 0
        for chi in (2*ii, -2*ii):
            assert cancel(C.subs(x, chi)) == 0
            assert cancel(C.diff(x).subs(x, chi)) != 0
            assert vanishes([g.xreplace(center).subs(x, chi) for g in nine])
        # For the generic weight, hold x,X,Y fixed, delete a or b from
        # the columns in (55), and solve the nine rows formally in s.
        sample = {v: expand(t).subs(x, 0) for v, t in center.items()} | {X: 2, Y: 3}
        assert lam.xreplace(sample)*sample[X]*sample[Y] != 0
        cols = [R, T, z, U, V, F, H, J, other, s]
        jac = Matrix(rows).jacobian(cols).xreplace(sample)
        minor = jac[:, :9]
        det = minor.det(method='domain-ge')
        assert det == [-28224, Rational(92512, 3)][k]
        first = (-minor.inv(method='DM')*jac[:, 9]).col_join(Matrix([1]))
        assert vanishes(jac*first) and first[2] == 0
        # r,p vanish all along (53), so (57) starts in order at least two.
        # One sample with a nonzero quadratic coefficient suffices.
        r1, p1 = first[0], first[1]
        coeff = p1**2*p0.xreplace(sample)+Rational(2, 3)*r1**2*q0.xreplace(sample)
        assert coeff == [Rational(-196, 2187), Rational(-392, 3481)][k]
        print('Sigma', k+2, 'minor', det, 'quadratic coefficient', coeff,
              'generic weight 2, both plane cuts simple.')


if __name__ == '__main__':
    check()
