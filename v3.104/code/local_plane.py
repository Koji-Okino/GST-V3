"""Exact checks for the plane in the diagonal section and the length-four cut.

Import the 13-coordinate v3.103 model from lifted.py.  The letter z below
homogenizes its coordinates.  It is not a component of the binary column.
All tests use characteristic zero and ordinary, unscaled Taylor coefficients.
"""
from lifted import (a, b, n, o, i, l, r, p, h, j, f, I0, L0, P, Q, la,
                    I, U1, val, quads, cubics, leading, deg)
from sympy import Matrix, Rational, cancel, symbols


def diagonal():
    # Two independent six-coordinate blocks.  The free f,o do not occur here.
    z, H, J, ell, ii, L, I1, PP, QQ = symbols('z H J ell ii L I1 PP QQ')
    R = 2*H*L*z/(QQ*ell + 2*L*z)
    T = 2*(J+2*z)*I1*z/(PP*(ii+2*z) + 2*I1*z)
    lam = 2*R*(H-R)/ell
    mu = -2*T*(J+2*z-T)/(ii+2*z)
    assert all(cancel(g) == 0 for g in (
        2*R*(H-R)-lam*ell, R**2*QQ-lam*L*z,
        2*T*(J+2*z-T)+mu*(ii+2*z), T**2*PP+mu*I1*z))
    for g in (R, T, lam, mu):
        assert g.subs(z, 0) == 0 and cancel(g.diff(z).subs(z, 0)) != 0
    print('Independent blocks: four identities and four simple zeros verified.')


transverse = (a, b, n, o, i, l, r, p)
fixed = ((h, 2), (j, 3), (f, 5), (I0, 7), (L0, 11))


def on_plane(g):
    for x in transverse:
        g = g.compose(x, 0)
    return g


def value(g):
    g = on_plane(g)
    for x, number in fixed:
        g = g.compose(x, number)
    return g.as_expr()


def direction(g):
    return g.diff(a) + g.diff(b)


def length_four():
    assert [deg(g) for g in quads + cubics] == [2]*6+[3]*11
    assert cubics[7:9] == [r*r*Q-la*L0, p*p*P+la*val(I, 1)]
    assert cubics[0] == val(U1, 0)
    for g in quads + cubics:
        top = leading(g)
        assert not on_plane(top) and not on_plane(direction(top))
    print('Plane and common first-order direction: 17 of 17 tests.')

    # X1 gives z=r^2 Q/(lambda L0), so z has no linear term and will
    # start in order at least four once r has zero linear coefficient.
    rows = [leading(g) for g in quads + [cubics[0]]]
    coords = (a, n, o, i, l, r, p)
    A = Matrix([[value(g.diff(x)) for x in coords] for g in rows])
    rhs = Matrix([-value(direction(direction(g)))/2 for g in rows])
    assert value(leading(la)) == -1
    assert A.det() == -12320 and rhs == Matrix([0, 0, 1, -1, 0, 0, -5])
    sol = A.inv()*rhs
    r2, p2 = sol[-2], sol[-1]
    assert (r2, p2) == (Rational(25, 56), -Rational(5, 88))
    # L0*X2 + I1*X1 = L0*p^2*P + I1*r^2*Q after homogenization.
    left, right = value(leading(val(I, 1)*Q)), value(leading(L0*P))
    assert (left, right) == (49, 88)
    fourth = left*r2**2 + right*p2**2
    assert fourth == Rational(7075, 704)
    print('Minor', A.det(), 'rhs', *rhs)
    print('r2', r2, 'p2', p2, 'fourth coefficient', fourth)


if __name__ == '__main__':
    diagonal()
    length_four()
    B = ((5**2 - 1)*2**4*3 - 4)*3**3
    assert B == 30996
    print('Base', B, 'three times', 3*B, 'seven halves', 7*B//2,
          'nine halves', 9*B//2, 'ten times', 10*B)
