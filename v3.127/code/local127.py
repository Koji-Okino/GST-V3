"""Recompute (37) over Q with full transforms and a different projective chart.

The determinant input and FLINT are shared with equalx127.py. No series
truncation is used. The values are lower bounds, since an irreducible
nonlinear factor contributes just one for each of its distinct roots.
"""
import limit
from flint import fmpq_mpoly_ctx, fmpq_poly, fmpq
from equalx127 import tests, minors

ring = fmpq_mpoly_ctx.get(('X', 'Y'))
X, Y = ring.gens()


def rational(poly):
    assert poly.degrees()[1] == poly.degrees()[3] == 0
    return ring.from_dict({(int(i), int(j)): int(v)
                           for (i, _, j, _), v in poly.to_dict().items()})


def reverse(f, index):
    degree = int(f.degrees()[index])
    return ring.from_dict({(degree-i, j) if index == 0 else (i, degree-j): v
                           for (i, j), v in f.to_dict().items()})


def at_zero(f):
    h = f.subs({'X': 0})
    assert h
    return fmpq_poly([h[(0, k)] for k in range(int(h.degrees()[1])+1)])


def translate(f, c):
    """Substitute Y+c by exact univariate composition for each power of X."""
    if not c:
        return f
    rows = {}
    for (i, j), v in f.to_dict().items():
        rows.setdefault(int(i), fmpq_poly())[int(j)] = v
    linear = fmpq_poly([c, 1])
    return ring.from_dict({(i, j): a for i, p in rows.items()
                           for j, a in enumerate(p(linear).coeffs()) if a})


def transform(f, m, vertical=False):
    """Use (X, XY) or (XY, X), then divide by X^m."""
    return ring.from_dict({(int(i+j)-m, int(i if vertical else j)): v
                           for (i, j), v in f.to_dict().items()})


def local(f, g):
    m = int(min(i+j for i, j in f.monoms()))
    n = int(min(i+j for i, j in g.monoms()))
    assert m > 0 and n > 0
    F, G = transform(f, m), transform(g, n)
    total = m*n + finite(F, G)
    # The omitted tangent direction is common precisely in this case.
    if at_zero(F).degree() < m and at_zero(G).degree() < n:
        total += local(transform(f, m, True), transform(g, n, True))
    return total


def finite(f, g):
    common = at_zero(f).gcd(at_zero(g))
    total = 0
    for factor, _ in common.factor()[1]:
        if factor.degree() > 1:
            total += factor.degree()
        else:
            c = -factor[0]/factor[1]
            total += local(translate(f, c), translate(g, c))
    return total


def bound(P, Q, center):
    def chart(f):
        return reverse(f, 0) if center is None else f.compose(X+center, Y)
    f, g = chart(P), chart(Q)
    # The coordinate change w = j + 1/Y puts all common points at finite Y.
    j = 0
    while f(0, j)*g(0, j) == 0:
        j += 1
    F, G = reverse(translate(f, j), 1), reverse(translate(g, j), 1)
    assert at_zero(F).degree() == f.degrees()[1] == P.degrees()[1]
    assert at_zero(G).degree() == g.degrees()[1] == Q.degrees()[1]
    return finite(F, G)


if __name__ == '__main__':
    A, B, C = map(rational, minors(tests()))
    centers = (0, 1, fmpq(1, 2), fmpq(1, 4), fmpq(3, 4), -2, None)
    for name, other, expected in [('R', B, [47, 139, 273, 3, 1, 2, 1145]),
                                  ('S', C, [37, 149, 289, 3, 1, 2, 1133])]:
        result = [bound(A, other, c) for c in centers]
        assert result == expected
        print('Full rational transforms', name, *result)
