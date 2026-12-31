"""Reconstruct (13) using determinants over ZZ before specializing the endpoints.

Run alongside the distribution's other programs. Only the comparisons at the
end import the two matrix builders. Inputs are (10), (11), v3.120 (7)-(10), and
the formulas of v3.126 Section 3. Fiber divisibility is a cited input.
"""
import limit
from flint import fmpz_mpoly_ctx
from math import factorial


def exact(f, g):
    a, b = divmod(f, g)
    assert not b
    return a


def coeff(f, var, n):
    for _ in range(n):
        f = f.derivative(var)
    return exact(f.subs({var: 0}), factorial(n))


def det(A, B, C):
    a, b, c = A
    d, e, f = B
    g, h, i = C
    return a*(e*i-f*h)-b*(d*i-f*g)+c*(d*h-e*g)


def reconstruct():
    # Lexicographic order puts t first for the monic divisions.
    R = fmpz_mpoly_ctx.get(('t', 'r', 'u', 'v', 'x', 'p', 'y', 'q'))
    t, r, u, v, x, p, y, q = R.gens()
    K, alpha, beta = t-1, r*u*p, 1-r*v*q
    A, B = t-alpha, t-beta
    I, L = t*K+r*(x+(q-x)*t), t*K+r*(p+(y-p)*t)
    W, V = r*u**2*x-t, K+r*v**2*y
    k = (1+u*u)*x+(1-2*u)*p
    relation = k-(1+v*v)*y-(1-2*v)*q
    P = exact(L*L*W+A*A*I*K, r*t)
    Q = exact(I*I*V-B*B*L*t, r*K)
    assert coeff(P-Q, 't', 3) == relation
    assert not (coeff(Q, 't', 3)-(k+p+q-2*x-2*y)) % relation
    D = (P-Q) % relation
    assert D.degrees()[0] == 2 and Q.degrees()[0] == 3

    # Three minors of the columns D, Q, tD in a basis dual to the
    # two endpoint evaluations divided by r and the two top coefficients.
    polys = D, Q, t*D
    A0, A1 = [[exact(f.subs({'t': j}), r) for f in polys] for j in (0, 1)]
    A2, A3 = [[coeff(f, 't', j) for f in polys] for j in (2, 3)]
    F, G, J = det(A0, A1, A3), det(A0, A2, A3), det(A1, A2, A3)
    a, b, h = A0[0], A1[0], A2[0]
    c, d, j, ell = A0[1], A1[1], A2[1], A3[1]
    assert all(f.degrees()[1] <= 1 for f in (a, b, c, d, h, j))
    Z = h*(j+ell)-ell*r*(b-a)
    assert F == h*(a*d-b*c)-ell*a*b
    assert G == a*Z-h*h*c and J == b*(Z+ell*h)-h*h*d
    assert h*F-b*G+a*J == 0
    theta = exact((-h.subs({'r': 0})*F+b.subs({'r': 0})*G-a.subs({'r': 0})*J), r)
    assert theta == h.derivative('r')*F-b.derivative('r')*G+a.derivative('r')*J
    assert theta.degrees()[1] == 2

    # v3.120 (7)-(10). Eliminate one endpoint before dividing each row.
    N = K*r*u*x, t*(alpha-1), t*K
    O = -K*beta, t*r*v*y, t*K
    U, Vrow = [], []
    for n, o in zip(N, O):
        rho = (L*o*W+2*A*B*K*n) % I
        eta = (I*n*V-2*A*B*t*o) % L
        U.append(exact(q*rho.subs({'t': 0})-x*rho.subs({'t': 1}), x*r*r))
        Vrow.append(exact(p*eta.subs({'t': 1})-y*eta.subs({'t': 0}), y*r*r))
    C = 2*(r*u*x+beta), 2*(alpha-1-r*v*y), r*((1+u*u)*x-q)-2*beta
    assert all(f.degrees()[1] <= 1 for row in (U, Vrow, C) for f in row)
    H = det(U, Vrow, C)
    assert all(f.degrees()[1] <= 3 for f in (F, G, J, H))
    return relation, theta, G, J, H


def specialize(data, endpoints, r, modulus=None):
    def reduce(f):
        return f if modulus is None else f % modulus
    def sub(f):
        return reduce(f.compose(0*r, r, *endpoints))
    rel, theta, G, J, H = map(sub, data)
    assert not rel
    out = [coeff(theta, 'r', i) for i in range(3)]
    for U, V in ((G-J, H), (G+J, H), (G, J)):
        cross = reduce(U.subs({'r': 0})*V-V.subs({'r': 0})*U)
        out.extend(coeff(cross, 'r', i) for i in (1, 2, 3))
    return out


if __name__ == '__main__':
    data = reconstruct()
    print('Endpoint quotients, three minors, quadratic identity and row determinant verified.')
    import pq128 as pq
    z, d, w, r = pq.z, pq.P, pq.W, pq.r
    u, v = z+d, z-d
    P = 1+z*w-u*v
    k = (w+1)*P-(w*w+4)*z
    direct = specialize(data, (u, v, w-2*v, P, w-2*u, P), r)
    # Lift the compressed outputs back to the initial polynomial ring.
    expected = pq.tests()
    assert len(expected) == 12
    for i, (f, g) in enumerate(zip(direct, expected)):
        assert exact(f, f.content()) == g.compose(z, P, w, r)*d**int(i >= 6)*k**int(i >= 9)
    print('All 12 lifted tests agree for p=q.')
    import isotropic128 as iso
    v, a, X, Y, r = iso.v, iso.a, iso.X, iso.Y, iso.r
    p, y = 1+v*v, 1-2*a+(2*v-1)*Y
    direct = specialize(data, (a, v, p*X, p, y, p*Y), r, a*a+1)
    reverse = specialize(data, (v, a, y, p*Y, p*X, p), r, a*a+1)
    assert direct == reverse[:6]+[-f for f in reverse[6:]]
    expected = iso.build()
    powers = (2, 2, 2, 3, 3, 4, 3, 3, 4, 3, 3, 3)
    assert len(expected) == 12
    for f, g, n in zip(direct, expected, powers):
        assert exact(f, f.content()) == g*p**n
    print('All 12 lifted tests agree for u^2=-1 and after endpoint interchange with the stated signs.')
