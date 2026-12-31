"""A second exact calculation for (21)-(31), independent of symmetry.py.

Use finite differences for the affine systems, small Sylvester matrices for
the first elimination, and integer interpolation for the last resultants.
"""
import limit
from collections import Counter
from pathlib import Path
import sympy as sp
from sympy import QQ, ZZ
from sympy.polys.rings import ring


def endpoint_orders():
    rows = (Path(__file__).resolve().parents[1]/'data/survivors.txt').read_text().splitlines()
    assert len(rows) == 96
    orders = Counter()
    for row in rows:
        word = row.split()[1].upper()
        cut = word.index('M')
        chart = word[cut+1:] + word[:cut]
        if chart.index('G') > chart.index('K'):
            chart = chart[::-1]

        def sign(c, a):
            # Monic finite quadratics are positive to the right of both marks.
            return (-1)**chart[chart.index(a)+1:].count(c)

        assert sign('F','K') == sign('H','K') == 1
        for c in 'IL':
            assert sign(c,'G') == sign(c,'K')
        if sign('I','G') == sign('L','K') and sign('I','K') == sign('L','G'):
            order = ''.join(c for c in chart if c in 'AGKB')
            orders[order] += 1
    assert orders == {'AGKB':66, 'BGKA':2}
    print('Orders compatible with the endpoint signs: AGKB 66, BGKA 2.')


def det(rows):
    if len(rows) == 1:
        return rows[0][0]
    return sum((-1)**j * a * det([r[:j] + r[j+1:] for r in rows[1:]])
               for j, a in enumerate(rows[0]) if a)


def affine_det(equations, n):
    # The zero vector and unit vectors recover all columns. Transpose to
    # put the columns in rows, which preserves the determinant.
    base = equations(*([0]*n))
    columns = []
    for i in range(n):
        vals = equations(*(int(i == j) for j in range(n)))
        columns.append([a-b for a, b in zip(vals, base)])
    return det(columns + [base])


def sylvester(F, G, z):
    def coeffs(P):
        return [P.coeff_wrt(z, j) for j in range(P.degree(z), -1, -1)]

    def shifts(a, count):
        return [[0]*j + a + [0]*(count-j-1) for j in range(count)]

    return det(shifts(coeffs(F), G.degree(z)) + shifts(coeffs(G), F.degree(z)))


def first_elimination():
    R, X, Y, Z = ring('X Y Z', QQ)  # xi, eta, tau
    _, U = ring('U', R)
    r, p = 1+X*Z, Z*(1-Y)/2
    q, c = Z*(1+Y)/2-1, 2*X*X*Y*Z-1
    A, B, G, K = U+r, U-r, U+1, U-1
    I, L, W = U**2+p*U+q, U**2-p*U+q, c-U

    def pair(F):
        a = b = R.zero
        for i in range(F.degree(), -1, -1):
            a, b = F.get((i,), R.zero)-q*b, a-p*b
        return [a, b]

    def rows_N(n, m):
        N, O = U**2+n*U+m, U**2-n*U+m
        return pair(L*O*W+2*A*B*K*N) + [(A*I*O+B*L*N).evaluate(U, 1)]

    def rows_H(h, k, f):
        H, J, F = U**2+h*U+k, U**2-h*U+k, U**2+f
        return pair(J*L-A*F*K) + [(H*I+B*F*G).evaluate(U, 1),
                                  (q*c+r*r)*f-2*r*q*k,
                                  pair(H*L*L*W+2*A*A*B*F*G*K)[0]]

    T = (L**2*W+A**2*I*K).exquo(G)
    M0 = T[(0,)]*T[(3,)] - T[(1,)]*T[(2,)]
    M1 = affine_det(rows_N, 2)
    M2 = affine_det(lambda *v: rows_H(*v)[:4], 3)
    M3 = affine_det(lambda *v: rows_H(*v)[:3] + [rows_H(*v)[4]], 3)
    S = 2*X+Y+1

    def strip(F, G):
        return F.exquo(G).primitive()[1]

    divisors = [Z**3*(Y-1), Y*Z**5, Z**3*(Y-1)*(2*q), Z**6*(Y-1)**2*(2*q)]
    E = [strip(f,g) for f,g in zip([M0,M1,M2,M3], divisors)]
    assert [f.degrees() for f in E] == [(4,4,2),(5,6,3),(3,4,3),(4,6,3)]
    divisors = [(Y-1)**4*S*S*X**5, S*S*X**2, (Y-1)**2*S*X]
    reduced = [strip(sylvester(f, E[0], Z), g).drop(Z)
               for f,g in zip(E[1:], divisors)]
    assert [f.degrees() for f in reduced] == [(12,11),(12,12),(16,15)]
    print('Affine determinants and first elimination verified through (28).')
    return E, reduced


def interpolated_resultant(F, G, ring_x, x):
    # Primitive integral inputs. Sylvester multihomogeneity bounds the
    # degree by deg_x(F) deg_y(G) + deg_y(F) deg_x(G).
    def coeffs(P):
        assert all(n.denominator == 1 for n in P.values())
        return [sum((n.numerator*x**i for (i,k), n in P.items() if k == j),
                    ring_x.zero) for j in range(P.degrees()[1], -1, -1)]

    f, g = coeffs(F), coeffs(G)
    n = F.degrees()[0]*G.degrees()[1] + F.degrees()[1]*G.degrees()[0]

    def at(i):
        a = ring_x.from_list([e.evaluate(x,i) for e in f])
        b = ring_x.from_list([e.evaluate(x,i) for e in g])
        assert a.degree() == len(f)-1 and b.degree() == len(g)-1
        return a.resultant(b)

    values = [at(i) for i in range(1, n+2)]
    ans, base, fact = ring_x.zero, ring_x.one, 1
    for j in range(1, n+2):
        value, rem = divmod(values[0], fact)
        assert not rem
        ans += value*base
        values = [b-a for a,b in zip(values, values[1:])]
        fact *= j
        base *= x-j
    return ans


def rational_check(R):
    ring_x, x = ring('x', ZZ)
    B = [interpolated_resultant(R[1], f, ring_x, x) for f in (R[0], R[2])]
    assert [f.degree() for f in B] == [276,372]
    expected = x**12*(x+1)**8*(2*x+1)**4*(4*x**2+2*x-1)**41
    assert expected.degree() == 106
    cofactors = [f.exquo(expected) for f in B]
    # Coprime reductions preserving both degrees imply coprimality over Q.
    b, c = [sp.Poly(f.as_expr(), modulus=65537) for f in cofactors]
    assert (b.degree(), c.degree()) == (170,266)
    assert b.gcd(c).degree() == 0
    print('Degrees 276 and 372. Exact division in Z[x] by the factor of degree 106.')
    print('Cofactors keep degrees 170 and 266 and are coprime modulo 65537. (29) holds over Q.')


def last_cases(E, R):
    X, Y, Z = sp.symbols('X Y Z')
    sq = sp.sqrt(5)
    alpha, phi, rho = (sq-1)/4, (1+sq)/2, (37+sq)/31

    def check(inputs, target, t, subs):
        polys = [sp.Poly(f.as_expr().subs(subs), t, extension=sq) for f in inputs]
        g = polys[0]
        for a in polys[1:]:
            g = g.gcd(a)
        assert g.monic() == sp.Poly(target, t, extension=sq).monic()

    check(R[1:], (Y-phi)**2*(Y-rho)**2*(Y+phi-1)**3*(Y+phi)**4, Y, {X:alpha})
    check(E, 1, Z, {X:alpha, Y:phi})
    root = -(274+130*sq)/19
    check(E, Z-root, Z, {X:alpha, Y:rho})
    assert sp.expand(2*alpha**2*rho*root-1-(1+alpha*root)) == 0
    print('Both cases in (30)-(31) verified over Q(sqrt(5)), including W(r)=0.')


if __name__ == '__main__':
    endpoint_orders()
    E, R = first_elimination()
    rational_check(R)
    last_cases(E, R)
