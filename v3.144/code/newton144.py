"""Second computation of (31)-(36) using endpoint arithmetic and integer interpolation.

Only the process limit is shared with the other checks. In particular, this
file neither imports low144.py nor reads any of its output.
"""
import limit
from itertools import combinations
from math import factorial
from flint import fmpz_mpoly_ctx, fmpz_poly

ctx = fmpz_mpoly_ctx.get(('t', 'r', 'u', 'v', 'X', 'Y'))
t, r, u, v, X, Y = ctx.gens()


def coefficient(f, index, power):
    return ctx.from_dict({e[:index] + (0,) + e[index+1:]: c
                          for e, c in f.terms() if e[index] == power})


def exact(f, g):
    quotient = f // g
    assert quotient * g == f
    return quotient


def primitive(f):
    assert f
    result = exact(f, f.content())
    return result if result.leading_coefficient() > 0 else -result


def phi(z):
    return z**2 - 2*z + 2


def psi(z):
    return z**2 - z - 1


def omega(z):
    return 9*z**4 - 18*z**3 - 11*z**2 + 10*z + 1


def B4(z):
    return phi(z)*psi(z)


def B6(z):
    return B4(z)*(z**2 - z + 1)


def B8(z):
    return B4(z)*omega(z)


# Impose (31) first. Here t denotes xi.
x, p = X*(2*u - 1), X*(u**2 + 1)
y, q = Y*(2*v - 1), Y*(v**2 + 1)
alpha, beta = r*u*p, 1 - r*v*q
I = t*(t-1) + r*((1-t)*x + t*q)
L = t*(t-1) + r*((1-t)*p + t*y)
A, B, W, V = t-alpha, t-beta, r*u**2*x-t, t-1+r*v**2*y
ell = (u-1)*(u-3)*X + (v-1)*(v-3)*Y
Pstar = exact(L**2*W + A**2*I*(t-1), t*r)
Qstar = exact(I**2*V - B**2*L*t, (t-1)*r)
assert coefficient(Pstar, 0, 3) == coefficient(Qstar, 0, 3) == ell
diff = Pstar - Qstar
assert diff.degrees()[0] == 2
h1 = exact(coefficient(diff, 0, 2), r)
assert h1.degrees()[1] == 0
assert not diff.compose(t, r, u, u, X, Y) % psi(u)

a = exact(diff.subs({'t': 0}), r*X**2)
b = exact(diff.subs({'t': 1}), r*Y**2)
ap = exact(a - B6(u), r*Y)
bp = exact(b - B6(v), r*X)
assert all(z.degrees()[i] == 0 for z in (ap, bp) for i in (0, 1, 4, 5))
assert ap.compose(t, r, v, u, X, Y) == bp
Z = ap + bp
assert B6(u).gcd(Z.resultant(B6(v), 'v')) == B4(u)
assert phi(u).gcd(Z.resultant(psi(v), 'v')) == 1
print('Endpoint expansion, exchange, both gcds in (33) and equal psi roots verified.')


def endpoints(f, left, right):
    """Horner recurrence modulo t(t-1) + r((1-t)left + t right).

    Store a linear remainder by its two endpoint values. Multiplication by
    t produces a quadratic whose leading term is the endpoint difference.
    Subtract that multiple of the modulus before adding the next coefficient.
    """
    c0 = c1 = ctx.constant(0)
    for k in range(f.degrees()[0], -1, -1):
        value = coefficient(f, 0, k)
        delta = c1 - c0
        c0, c1 = value-r*left*delta, value+c1-r*right*delta
    return c0, c1


def cross(a, b):
    return [a[i-2]*b[i-1] - a[i-1]*b[i-2] for i in range(3)]


def dot(a, b):
    return sum(i*j for i, j in zip(a, b, strict=True))


R, S, D, E = [], [], [], []
for N, O in [((t-1)*r*u*x, (1-t)*beta), (t*(alpha-1), t*r*v*y), (t*(t-1), t*(t-1))]:
    a0, a1 = endpoints(L*O*W + 2*A*B*(t-1)*N, x, q)
    b0, b1 = endpoints(I*N*V - 2*A*B*t*O, p, y)
    R.append(exact(a0, r**2*x))
    S.append(exact(b1, r**2*y))
    D.append(R[-1]*q - exact(a1, r**2))
    E.append(S[-1]*p - exact(b0, r**2))
C = [2*(r*u*x+beta), -2*(r*v*y+1-alpha), r*((1+u*u)*x-q)-2*beta]
H, P, Q = dot(cross(D, E), C), dot(cross(D, C), R), dot(cross(E, C), S)
assert [z.degrees()[1] for z in (H, P, Q)] == [3, 4, 4]


def minors(uu, vv, xx, yy):
    h, h0, p0, q0 = (f.compose(t, r, uu, vv, xx, yy) for f in (h1, H, P, Q))
    cols = [[coefficient(f, 1, i) for f in (h0, r*h0, p0, q0)] for i in range(5)]

    def minor(omit):
        # Laplace expansion along the first two rows.
        subset = [k for k in range(5) if k != omit]
        z = ctx.constant(0)
        for i, j in combinations(range(4), 2):
            rest = [k for k in range(4) if k not in (i, j)]
            a, b, c, d = (cols[subset[k]] for k in [i, j] + rest)
            z += (-1)**(i+j-1)*(a[0]*b[1]-b[0]*a[1])*(c[2]*d[3]-d[2]*c[3])
        return z

    return h, minor(1), minor(2)


for i in (1, 3):
    for j in (1, 3):
        hh, m1, m2 = minors(ctx.constant(i), ctx.constant(j), ctx.constant(1), Y)
        assert primitive(hh.gcd(m1).gcd(m2)) == 1
print('Degrees in r: 3, 4, 4. All four exceptional gcds are primitive constants.')

hh, m1, m2 = minors(u, v, (v-1)*(v-3), -(u-1)*(u-3))
assert hh.compose(t, r, v, u, X, Y) == hh
assert B8(u).gcd(hh.resultant(B8(v), 'v')) == B4(u)
assert phi(u).gcd(hh.resultant(psi(v), 'v')) == 1
assert hh % psi(v) % psi(u) == 50*(2*u*v-u-v-2)
print('Normalized exchange and (36) verified.')


def specialization(f):
    du, dv = f.degrees()[2:4]
    table = [[0]*(du+1) for _ in range(dv+1)]
    for e, c in f.terms():
        i, j = e[2:4]
        assert sum(e) == i+j
        table[j][i] = c
    rows = [fmpz_poly(row) for row in table]

    def evaluate(value):
        z = fmpz_poly([row(value) for row in rows])
        assert z.degree() == dv
        return z

    return evaluate


def interpolate(f, g, bound):
    # The Sylvester determinant uses dv(g) rows from f and dv(f) from g.
    a, b = f.degrees()[2:4]
    c, d = g.degrees()[2:4]
    assert a*d + b*c == bound
    left, right = specialization(f), specialization(g)
    values = [left(i).resultant(right(i)) for i in range(4, 5+bound)]
    newton = []
    for i in range(bound+1):
        value, rem = divmod(values[0], factorial(i))
        assert rem == 0
        newton.append(value)
        values = [y-x for x, y in zip(values, values[1:])]
    result = fmpz_poly([])
    for i in range(bound, -1, -1):
        result = fmpz_poly([-4-i, 1])*result + newton[i]
    extra = 7+bound
    assert result(extra) == left(extra).resultant(right(extra))
    print('Degree bound', bound, 'samples', bound+1, 'extra check at', extra,
          'resultant degree', result.degree())
    return primitive(result)


r1 = interpolate(hh, primitive(m1), 684)
r2 = interpolate(hh, primitive(m2), 648)
assert (r1.degree(), r2.degree()) == (613, 583)
z = fmpz_poly([0, 1])
gcd = r1.gcd(r2)
assert gcd.degree() == 325
assert gcd == (phi(z)*psi(z)**6*omega(z)**2*(z*z+1)**10*(2*z-1)**20
               * z**40*(z-3)**110*(z-1)**113)
print('Primitive gcd degree 325. All factors and exponents of (35) verified.')
