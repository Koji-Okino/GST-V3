"""Disjoint interpolation and a projective line test for adjacent nodes."""
import limit
from functools import lru_cache
from itertools import combinations, permutations, product
from math import lcm, prod

from flint import fq_default_ctx, fq_default_poly_ctx, nmod_mat, nmod_poly
from sympy import isprime


def det(A, B):
    return A[0] * B[1] - A[1] * B[0]


def combine(a, R, b, U):
    return tuple(a*x + b*y for x, y in zip(R, U))


def disjoint():
    p, g = 397, 20
    assert isprime(p) and g*g % p == 3
    t = nmod_poly([0, 1], p)
    r, c = pow(2, -1, p), -2*pow(g, -1, p)
    R = (19 + 0*t, 1 + 0*t)
    U = (r*g*t + 8, -r + 0*t)
    f = t*t - 1

    def bil(V, W):
        return V[0]*W[0] + f*V[1]*W[1]

    K, h = c*det(R, U), bil(R, U)
    i, j = bil(R, R), bil(U, U)
    P = h*h - 6*r**3*t*h*K + 3*r**3*f*K*K
    S = h*h - 3*r**3*t*h*K + (18*t*t - 27)*r**5*K*K
    A, B = [sorted(int(z) for z, m in F.roots()) for F in (P, S)]
    assert A == [14, 46, 164, 243] and B == [140, 178, 183, 248]
    assert all(F(z) for z in A+B for F in (K, h, i, j, f))
    L = (combine(-2*h, R, i, U), combine(-j, R, 2*h, U),
         combine(-h*pow(3, -1, p) - t*K*r, R, i, U))

    def row(direction, z):
        x, y = (int(v(z)) for v in direction)
        return [z*y, y, -x], [r*(g*z*z*y - z*x) % p]

    n, det_product, disc_product = 0, 1, 1
    for (x, y), z in product(permutations(A, 2), B):
        mat, rhs = zip(*(row(d, k) for d, k in zip(L, (x, y, z))))
        M = nmod_mat(mat, p)
        assert M.det()
        det_product = det_product*int(M.det()) % p
        a, b, e = map(int, M.solve(nmod_mat(rhs, p)).entries())
        V = (-r*g*t*t + a*t + b, -r*t + e)
        factors = [c*det(U, V), c*det(V, R), K]
        X = prod(factors)
        N = (t-x)*(t-y)*(t-z)
        diagonal = [i, j, bil(V, V)]
        E = sum(q*q*H for q, H in zip(factors, diagonal))
        R0 = 3*(2*E*t + X*(2*t*t+1))
        delta = R0**2 - 64*(2*E+3*X*t)*prod(diagonal)
        G, rem = divmod(delta, N*N)
        assert not rem and G.degree() == 6 and G.discriminant()
        disc_product = disc_product*int(G.discriminant()) % p
        n += 1
    assert (n, det_product, disc_product) == (48, 45, 342)
    print("D modulo 397: P roots", *A, "and S roots", *B)
    print("48 assignments, determinant product 45, discriminant product 342.")


def adjacent():
    p, g = 10009, 3766
    assert isprime(p) and g*g % p == 3
    c, r = -2*pow(g, -1, p), pow(2, -1, p)
    t = nmod_poly([0, 1], p)

    def specialize(x):
        m, n, a, b, d, e = [u*x+v for u, v in zip(
            (3, 5, 1, 4, 6, 8), (5, 9, 2, 17, 12, 8))]
        w = (m*m+n*n) % p
        R, U = (t+a, t*0+b), (-t*r+d, -t*(r*g % p)+e)
        pV = (-r % p, r*g % p)

        def bil(V, W):
            return ((t+m)*V[0]*W[0] + (t-m)*V[1]*W[1]
                    + n*(V[0]*W[1]+V[1]*W[0]))

        K, h = c*det(R, U), bil(R, U)
        i, j = bil(R, R), bil(U, U)
        P = h*h - 6*r**3*t*h*K + 3*r**3*(t*t-w)*K*K
        assert P.degree() == 6 and P[6] == 1
        L = combine(-2*h, R, i, U), combine(-j, R, 2*h, U)
        rows = [(Y, -X, t*det(pV, (X, Y))) for X, Y in L]

        # Check (51) against [t p_V + q_V, L] as an identity in q_V.
        # Its constant term detects a sign change invisible to the gcd.
        for direction, (u, v, constant) in zip(L, rows, strict=True):
            for x0, y0 in ((0, 0), (1, 0), (0, 1)):
                V = (t*pV[0] + x0, t*pV[1] + y0)
                assert x0*u + y0*v + constant == det(V, direction)

        def eigen(u, v):
            return (n*(u*u-v*v)-2*m*u*v) % p

        ER = eigen(a+m, b+n)
        EU = eigen(d-r*(m+g*n), e-r*(n-g*m))
        B = b*r*(g*d-e) % p
        D = P.discriminant()
        C = K.resultant(h)
        values = (C, B, ER*EU % p, w, K.discriminant(),
                  K.resultant(P.derivative().derivative()), D)
        return P, rows, [int(v) for v in values]

    @lru_cache(None)
    def fields(d):
        F = fq_default_ctx(p, d)
        return F, fq_default_poly_ctx(F)

    def products(P, rows):
        # Factor degrees determine a splitting field. Only simple fibers
        # are used for interpolation of the two symmetric polynomials.
        d = lcm(*(f.degree() for f, e in P.factor()[1]))
        F, polys = fields(d)

        def lift(f):
            return polys([int(x) for x in f.coeffs()])

        roots = [z for z, e in lift(P).roots()]
        assert len(roots) == 6
        L = [[[lift(f)(z) for f in row] for z in roots] for row in rows]
        out = []
        for index in (0, 1):
            value = F.one()
            count = 0
            for i, j in combinations(range(6), 2):
                a, b, h = L[index][i]
                u, v, w = L[index][j]
                cross = (b*w-h*v, h*u-a*w, a*v-b*u)
                for k in range(6):
                    if k in (i, j):
                        continue
                    S = L[1-index][k]
                    value *= sum(x*y for x, y in zip(cross, S))/(roots[i]-roots[j])
                    count += 1
            assert count == 60 and F(int(value)) == value
            out.append(int(value))
        return out

    xs, vals = [], []
    for x in range(p):
        P, rows, data = specialize(x)
        if data[-1] == 0:
            continue
        xs.append(x)
        vals.append(products(P, rows) + data)
        if len(xs) == 721:
            break
    assert len(xs) == 721
    modulus = prod(t-x for x in xs)
    derivative = modulus.derivative()
    basis = [(modulus//(t-x))*pow(int(derivative(x)), -1, p) for x in xs]

    def interpolate(ys):
        return sum(y*B for y, B in zip(ys, basis))

    FR, FU, C, B, E, W, DK, H, DP = map(interpolate, zip(*vals))
    assert [f.degree() for f in (FR, FU, C, B, E, W, DK, H, DP)] == [
        720, 720, 6, 2, 6, 2, 2, 8, 30]
    assert not C % B and not DP % (C*C)
    CE = C*E
    assert CE.gcd(CE.derivative()*W*DK*H*(DP//(C*C))).is_one()
    common = FR.gcd(FU)
    assert common.degree() == 484
    assert common == (B**76*(C//B)**68*E**10).gcd(nmod_poly([], p))
    print("Both rows in (51) agree with the full affine determinant.")
    print("A modulo 10009: 721 samples, degrees 720 and 720, gcd degree 484.")
    print("CE squarefree of degree 12, transverse collisions and gcd formula verified.")


if __name__ == "__main__":
    disjoint()
    adjacent()
