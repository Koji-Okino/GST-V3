"""Reconstruct (19) symbolically before imposing any special endpoint ratios."""
import limit
from flint import fmpz_mpoly_ctx

ring = fmpz_mpoly_ctx.get(('t', 'r', 'u', 'v', 'x', 'p', 'y', 'q'))
t, r, u, v, x, p, y, q = ring.gens()
k = (1+u*u)*x + (1-2*u)*p
relation = k - (1+v*v)*y - (1-2*v)*q
ell = k + p + q - 2*x - 2*y
K, alpha, beta = t-1, r*u*p, 1-r*v*q
I, L = t*K+r*((1-t)*x+t*q), t*K+r*((1-t)*p+t*y)
W, V = r*u*u*x-t, K+r*v*v*y
A, B = t-alpha, t-beta


def exact(f, n):
    g, rem = divmod(f, n)
    assert not rem
    return g


def at(f, n):
    return f.subs({'t': n})


def remainder(f, a, b):
    # Reduce powers of t using t^2 = a + bt, returning values at 0 and 1.
    c, d = 0*t, 0*t
    h, j = t**0, 0*t
    while f:
        constant = at(f, 0)
        c, d = c + h*constant, d + j*constant
        h, j = a*j, h + b*j
        f = exact(f-constant, t)
    return c, c+d


def cubic_H():
    N, O = (K*r*u*x, t*(alpha-1), t*K), (-K*beta, t*r*v*y, t*K)
    D, E = [], []
    for n, o in zip(N, O):
        rho0, rho1 = remainder(L*o*W+2*A*B*K*n, -r*x, 1+r*(x-q))
        eta0, eta1 = remainder(I*n*V-2*A*B*t*o, -r*p, 1+r*(p-y))
        D.append(q*exact(rho0, r*r*x) - exact(rho1, r*r))
        E.append(p*exact(eta1, r*r*y) - exact(eta0, r*r))
    C = (2*(r*u*x+beta), 2*(alpha-1-r*v*y), r*((1+u*u)*x-q)-2*beta)
    return sum(C[i]*(D[i-2]*E[i-1]-D[i-1]*E[i-2]) for i in range(3))


def other_cubics():
    # Evaluate (17) at t = 0,1,-1. Use the numerator derivative
    # at a removable zero. The symmetric second difference extracts [t^2].
    P = L**2*W+A**2*I*K
    Q = I**2*V-B**2*L*t
    assert not at(P, 0) and not at(Q, 1)
    P0, P1, Pm = exact(at(P.derivative('t'), 0), r), exact(at(P, 1), r), exact(at(P, -1), -r)
    Q0, Q1, Qm = exact(at(Q, 0), -r), exact(at(Q.derivative('t'), 1), r), exact(at(Q, -1), -2*r)
    a, b = exact(P0-Q0, r), exact(P1-Q1, r)
    c, d = exact(Q0, r), exact(Q1, r)
    j = exact(Qm+Q1-2*Q0, 2)
    h = exact(Pm+P1-2*P0, 2)-j
    assert all(f.degrees()[1] <= 1 for f in (a,b,c,d,h,j))
    Qhat = r*((1-t)*c+t*d)+j*t*K+ell*(t**3-t)
    Dhat = r*((1-t)*a+t*b)+h*t*K
    assert not (Q-r*K*Qhat) % relation
    assert not (P-r*t*(Qhat+Dhat)) % relation
    Z = h*(j+ell)-ell*r*(b-a)
    F = h*(a*d-b*c)-ell*a*b
    G, J = a*Z-h*h*c, b*(Z+ell*h)-h*h*d
    theta = h.derivative('r')*F-b.derivative('r')*G+a.derivative('r')*J
    assert theta.degrees()[1] <= 2
    return theta, G, J


def coefficients(f):
    # Recover four coefficients by evaluation at r = 0,1,-1,2.
    assert f.degrees()[1] <= 3
    a, b, c, d = (f.subs({'r': j}) for j in (0,1,-1,2))
    f2, f3 = exact(b+c-2*a, 2), exact(d-3*b+3*a-c, 6)
    return a, b-a-f2-f3, f2, f3


def tests():
    theta, G, J = other_cubics()
    H = cubic_H()
    out = list(coefficients(theta)[:3])
    for U, V in ((G-J, H), (G+J, H), (G, J)):
        m, n = coefficients(U), coefficients(V)
        out.extend(m[0]*n[i]-m[i]*n[0] for i in (1,2,3))
    return out


if __name__ == '__main__':
    actual = tests()
    import construct129
    data = construct129.reconstruct()
    assert data[0] == relation
    expected = construct129.specialize(data, (u,v,x,p,y,q), r, relation)
    assert len(actual) == len(expected) == 12
    for i, (f, g) in enumerate(zip(actual, expected)):
        assert g and not (f-g) % relation, i
        reflected = f.compose(t,r,v,u,y,q,x,p)
        sign = 1 if i < 6 else -1
        assert not (f-sign*reflected) % relation, i
    print('All 12 tests and their reflection signs agree modulo the endpoint relation over the integers.')
