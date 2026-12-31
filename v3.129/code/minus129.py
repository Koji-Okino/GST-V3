"""Exclude u = -1 at length three by an extra affine row and Theta_0.

Only SymPy, python-flint and the common memory-limit module are needed.
All polynomials are over the integers until the final rational basis.
"""
import limit
from math import factorial, comb
from flint import fmpz_mpoly_ctx, fmpz_poly, fmpz
import sympy as sp

ring = fmpz_mpoly_ctx.get(('t', 'r', 'z', 'v', 'Y'))
t, r, z, v, Y = ring.gens()
K, J = 2*z+3, (1+v*v)*Y+1-2*v
u = -1
x, p, y, q = z*J, J, K*Y, K
common = (1+u*u)*x+(1-2*u)*p
assert common == (1+v*v)*y+(1-2*v)*q == K*J


def exact(f, g):
    h, rem = divmod(f, g)
    assert not rem
    return h


def strip(f, units):
    assert f
    for g in units:
        while not f % g:
            f = exact(f, g)
    return exact(f, f.content())


def rows():
    # v3.120 (6)-(10).
    k = t-1
    alpha, beta = r*u*p, 1-r*v*q
    A, B = t-alpha, t-beta
    I, L = t*k+r*(x+(q-x)*t), t*k+r*(p+(y-p)*t)
    W, V = r*u*u*x-t, k+r*v*v*y
    N, O = (k*r*u*x, t*(alpha-1), t*k), (-k*beta, t*r*v*y, t*k)
    R, D, E = [], [], []
    for n, o in zip(N, O):
        rho = (L*o*W+2*A*B*k*n) % I
        eta = (I*n*V-2*A*B*t*o) % L
        R.append(exact(rho.subs({'t': 0}), r*r*x))
        D.append(q*R[-1]-exact(rho.subs({'t': 1}), r*r))
        E.append(p*exact(eta.subs({'t': 1}), r*r*y)-exact(eta.subs({'t': 0}), r*r))
    C = [2*(r*u*x+beta), -2*(r*v*y+1-alpha), r*((1+u*u)*x-q)-2*beta]
    T = [exact(2*f-2*(p+x)*g, r) for f, g in zip(R, C)]
    for row in (D, E, C, T):
        assert all(f.degrees()[0] <= 0 and f.degrees()[1] <= 1 for f in row)
        yield [f.subs({'r': 0}) for f in row]+[f.derivative('r') for f in row]


def theta():
    # v3.123 (37), v3.124 (21), v3.125 (19), v3.128 (12).
    a = (u*u-1)*p*p+2*u*(1-u)*p*x-x*x
    b = (v*v-1)*q*q+2*v*(1-v)*q*y-y*y
    h = -common
    Z = common*(p-2*x)
    c, d, ell = x*x, -y*y-b, common+p+q-2*x-2*y
    F, G, J0 = h*(a*d-b*c)-ell*a*b, a*Z-h*h*c, b*(Z+ell*h)-h*h*d
    h1 = a+b+2*((u*u+v*v)*x*y-(u+v)*p*q+p*y+q*x)
    a1 = u*u*p*(2*x*y-p*q)+v*v*x*x*y
    b1 = v*v*q*(2*x*y-p*q)+u*u*x*y*y
    return h1*F-b1*G+a1*J0


def minor(matrix, columns):
    if len(matrix) == 1:
        return matrix[0][columns[0]]
    return sum((-1)**i*matrix[0][j]*minor(matrix[1:], columns[:i]+columns[i+1:])
               for i, j in enumerate(columns))


def equations():
    M = list(rows())
    names = ['0123', '0124', '0125', '0134', '0234']
    eqs = [minor(M, list(map(int, name))) for name in names]+[theta()]
    reduced = [strip(f, [z, v, Y, K, J]) for f in eqs]
    deg = [tuple(map(int, f.degrees()[2:])) for f in reduced]
    print('Degrees in z, v, Y', deg)
    assert deg == [(3, 2, 3), (4, 3, 3), (4, 5, 4), (4, 4, 4), (4, 2, 3), (5, 8, 5)]
    return reduced

def interpolate(A,B):
    # Exact resultant in v by integer Lagrange interpolation in z.
    bound = int(A.degrees()[3]*B.degrees()[2]+A.degrees()[2]*B.degrees()[3])
    def unpack(U):
        vals = [fmpz_poly() for _ in range(int(U.degrees()[3])+1)]
        for (_,_,i,j,k),a in U.terms():
            assert k == 0
            vals[int(j)][int(i)] = a
        return vals
    left,right = unpack(A),unpack(B)
    def value(n):
        a,b = [fmpz_poly([f(n) for f in row]) for row in (left,right)]
        assert a.degree()+1 == len(left) and b.degree()+1 == len(right)
        return a.resultant(b)
    vals = [(-1)**(bound-i)*comb(bound,i)*value(i+7) for i in range(bound+1)]
    def tree(i,j):
        if i == j:
            return fmpz_poly([-i-7,1]), fmpz_poly([vals[i]])
        k = (i+j)//2
        l,a = tree(i,k)
        r,b = tree(k+1,j)
        return l*r,l*b+r*a
    numerator = tree(0,bound)[1]
    denom = fmpz(factorial(bound))
    out = numerator//denom
    assert out*denom == numerator and out(bound+8) == value(bound+8)
    print('Sylvester bound',bound,'interpolation points',bound+1,'degree',out.degree())
    return out


def terminal(polys):
    V, Y0 = sp.symbols('v Y')
    def evaluate(f):
        d = int(f.degrees()[2])
        table = {}
        for (_, _, i, j, k), c in f.terms():
            key = int(j), int(k)
            table[key] = table.get(key, 0)+int(c)*(-5)**int(i)*3**(d-int(i))
        return sp.Poly.from_dict(table, (V, Y0), domain=sp.QQ).primitive()[1].as_expr()
    basis = sp.groebner(list(map(evaluate, polys)), V, Y0, order='grevlex', domain=sp.QQ)
    assert list(basis) == [1]
    print('Basis at z = -5/3 over QQ', list(basis))


if __name__ == '__main__':
    polys = equations()
    elim = [strip(polys[i].resultant(polys[j], 'Y'), [z, v, K])
            for i, j in [(0, 1), (4, 2), (3, 2), (1, 5)]]
    degrees = [tuple(map(int, f.degrees()[2:4])) for f in elim]
    assert degrees == [(19, 12), (21, 20), (22, 30), (31, 34)]
    print('Degrees in z, v', degrees)
    A, B, C = [interpolate(elim[0], f) for f in elim[1:]]
    assert (A.degree(), B.degree(), C.degree()) == (614, 817, 992)
    G = A.gcd(B).gcd(C)
    G = G//G.content()
    Z = fmpz_poly([0, 1])
    assert G == (Z+1)**4*(3*Z+5)**21
    print("Primitive gcd (z+1)^4 (3z+5)^21 verified.")
    terminal(polys)
