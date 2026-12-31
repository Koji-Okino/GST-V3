"""The three remaining leading-factor exclusions from affine annihilators."""
from functools import lru_cache
from minus129 import interpolate
import limit
from math import factorial
from flint import fmpz_mpoly_ctx, fmpz_poly
import sympy as sp

ring = fmpz_mpoly_ctx.get(('t', 'r', 'z', 'v', 'Y'))
t, r, z, v, Y = ring.gens()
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
    R, D, E, S = [], [], [], []
    for n, o in zip(N, O):
        rho = (L*o*W+2*A*B*k*n) % I
        eta = (I*n*V-2*A*B*t*o) % L
        R.append(exact(rho.subs({'t': 0}), r*r*x))
        D.append(q*R[-1]-exact(rho.subs({'t': 1}), r*r))
        S.append(exact(eta.subs({'t': 1}), r*r*y))
        E.append(p*S[-1]-exact(eta.subs({'t': 0}), r*r))
    C = [2*(r*u*x+beta), -2*(r*v*y+1-alpha), r*((1+u*u)*x-q)-2*beta]
    F = R if case == 'B' else [f-p*g for f, g in zip(E, S)]
    a = F[2].subs({'r': 0})
    T = [exact(2*f+a*g, r) for f, g in zip(F, C)]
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



def projected(forms, units):
    f, g, h, i, j, l, m, th = forms
    def det(rows):
        n = len(rows)
        assert all(F.degrees()[4] < n for F in rows)
        def coef(F, a):
            for _ in range(a):
                F = F.derivative('Y')
            return exact(F.subs({'Y':0}), factorial(a))
        mat = [[coef(F, d) for d in range(n)] for F in rows]
        @lru_cache(None)
        def rec(cols):
            if not cols:
                return z**0
            return sum((-1)**ix*mat[n-len(cols)][j]*rec(cols[:ix]+cols[ix+1:])
                       for ix, j in enumerate(cols))
        return strip(rec(tuple(range(n))), units)
    A = det([f, g, Y*g, j, m] if case=='B' else [f, g, Y*g, i, j])
    B = det([f, g, Y*g, i, m])
    C = det([f, g, Y*g, j, l])
    D = det([g, Y*Y*g, h, j, m, th] if case=='C' else [f, Y*f, g, h, Y*j, th])
    H = A.gcd(B)
    assert A in [H*(3*v-1), -H*(3*v-1)]
    assert B in [H*(3*v*v-3*v+2), -H*(3*v*v-3*v+2)]
    return H, C, D


def main(c):
    global case, u, x, y, p, q, common
    case = c
    u = z
    X, P = {'B':(3*z-1, z+1), 'C':(-z**0, z**0), 'D':(2*z-1, z)}[case]
    K = (1+u*u)*X+(1-2*u)*P
    J = (1+v*v)*Y+1-2*v
    x, p, y, q = X*J, P*J, Y*K, K
    common = (1+u*u)*x+(1-2*u)*p
    assert common == (1+v*v)*y+(1-2*v)*q == K*J
    units = [z, v, z-1, v-1, z+1, v+1]
    units.extend({'B':[3*z-1, 3*z*z-3*z+2], 'C':[z+2], 'D':[2*z-1, z*z-z+1]}[case])
    names = ['0123', '0124', '0125', '0134', '0234', '0235', '1234']
    M = list(rows())
    forms = [strip(minor(M, list(map(int, name))), units+[Y,J]) for name in names]
    forms.append(strip(theta(), units+[Y,J]))
    degrees = [tuple(map(int, f.degrees()[2:])) for f in forms]
    print(case, 'equation degrees', degrees, flush=True)
    H, U, V = projected(forms, units)
    print(case, 'projected degrees', [f.degrees()[2:4] for f in (H,U,V)], flush=True)
    return forms, H, U, V


def terminal(H, U, V):
    zz, vv = sp.symbols('z v')
    def conv(F):
        assert all(not a and not b and not k for (a,b,i,j,k),c in F.terms())
        return sp.Poly.from_dict({(int(i), int(j)): int(c) for (_,_,i,j,_),c in F.terms()},
                                 (zz, vv), domain=sp.QQ).as_expr()
    for f in [zz*zz+4*zz-1, 2*zz*zz+5*zz+1]:
        polys = [sp.rem(conv(p), f, zz) for p in (H, U, V)]
        basis = sp.groebner([f]+polys, vv, zz, domain=sp.QQ, order='lex')
        assert list(basis) == [1]
        print('C basis over QQ for', f, list(basis), flush=True)


if __name__ == '__main__':
    Z = fmpz_poly([0,1])
    targets = {
        'B': ((1195,1714), Z**59*(3*Z-1)**28*(Z+1)**90*(Z-1)**149),
        'C': ((559,880), Z**54*(Z+1)**2*(Z+2)**21*(Z*Z+4*Z-1)**2*(2*Z*Z+5*Z+1)**2),
        'D': ((1418,1934), Z**78*(Z+1)*(2*Z-1)**75*(Z-1)**146),
    }
    for case in 'BCD':
        forms, H, U, V = main(case)
        a, b = interpolate(H, U), interpolate(H, V)
        G = a.gcd(b)
        G = G//G.content()
        assert (a.degree(), b.degree()) == targets[case][0]
        assert G == targets[case][1]
        print(case, 'primitive gcd of degree', G.degree(), 'verified.', flush=True)
        if case == 'C':
            terminal(H, U, V)
