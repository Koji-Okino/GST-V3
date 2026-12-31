"""Exact exclusion of endpoint 1. In scale148, the ring slots x,y stand for m,n."""
import limit
from hashlib import sha256
from math import comb, factorial
from flint import fmpz_poly
from scale148 import (u, v, m, p, n, q, r, t, chart, calc, coeff, exact,
                      Kbuild, minors, line, multi, Q)


def swap(g):
    # The inherited univariate and number-field routines use slot 0.
    return g.compose(v, u, m, p, n, q, r, t)


def univariate(g):
    return line(swap(g))


def field_gcd(f, *polys):
    # Ascending powers of n, over Q[v]/(f).
    assert all(all(e[j] == 0 for j in (0, 2, 3, 5, 6, 7))
               for g in polys for e in g.to_dict())
    return multi([Q(swap(g)) for g in polys], Q(swap(f)), 4)


def bidegree(g):
    assert g and not any(d for j,d in enumerate(g.degrees()) if j not in (1,4))
    return g.degrees()[1], g.degrees()[4]


def rows(g):
    d, a = bidegree(g)
    data = [[0]*(d+1) for j in range(a+1)]
    for exponents, value in g.terms():
        data[exponents[4]][exponents[1]] = value
    return [fmpz_poly(row) for row in data]


def interpolate(f, g, degree_bound):
    """The Lagrange numerator for consecutive nodes, with denominator N!."""
    F, G = rows(f), rows(g)
    a, b = len(F)-1, len(G)-1
    d, e = [max(z.degree()-j for j,z in enumerate(L)) for L in (F,G)]
    N = b*d + a*e + a*b
    assert degree_bound == N

    def value(s):
        A, B = [fmpz_poly([z(s) for z in L]) for L in (F,G)]
        assert A.degree() == a and B.degree() == b
        return A.resultant(B)

    def combine(i, j):
        if j == i+1:
            term = (-1)**(N-i)*comb(N,i)*value(9+i)
            return fmpz_poly([term]), fmpz_poly([-9-i,1])
        k = (i+j)//2
        x, y = combine(i, k)
        z, w = combine(k, j)
        return x*w + y*z, y*w

    numerator, _ = combine(0,N+1)
    scale = factorial(N)
    poly = numerator // scale
    assert poly*scale == numerator and poly(N+11) == value(N+11)
    return poly


# Decimal coefficients in increasing degree, separated by single ASCII spaces.
# One trailing LF. Include all zeros and keep both the sign and the content.
expected_digests = {
    441: '53b875ceb92545fd1021c4bf57fa2465982135d92f5dd1f53687dacbb5c39ea8',
    397: 'b447bd9dc68317196e93f53239ea83f8cbfe63955a91a5e76fe95ff790d39a96',
    1476: 'acd06a1f9d21cbc14511e2cf72b415ccd8c963c7e06dd211fd07c43d2dd63d47',
    1330: '6a1abaae810ea9799d9d7848e8ab3c30e8e9ae92a9dc3f9daaafb36aeabe5260',
}


def check_digest(poly):
    data = (' '.join(map(str,poly.coeffs()))+'\n').encode('ascii')
    digest = sha256(data).hexdigest()
    assert digest == expected_digests[poly.degree()]
    print('Coefficient SHA256',poly.degree(),digest)


def main():
    one = 1+0*u
    X, P, Y, Qv = chart(one,v,m,n)
    A, B, C, M, h, ell = calc(one,v,m,n)[:6]
    assert X-P == 1-m and ell == (v-1)*(v-3)*n+2*v-7
    A0, A1, A2 = [coeff(A,i) for i in range(3)]
    F = exact(A0,5*one)
    F0 = exact(F,v-1)
    assert bidegree(F0) == (5,2)
    K01, K02, _ = Kbuild(one,v,m,n)
    k,l = [exact(g,F) for g in (K01,K02)]
    V,W = [exact(g,X*Y) for g in minors(one,v,m,n)]
    assert k.subs({'x':1}) == -25*F*(Qv-Y)
    psi, chi, delta = v*v-v-1, v*v-v+1, 8*v**3-4*v*v-4*v-1
    for f in (v-3,psi,chi,delta):
        assert univariate(f).factor()[1] == [(univariate(f),1)]
    print('Endpoint 1. Common factor, specialization at m=1 and four field factors verified.')

    # F=0 forces both remaining coefficients of A to vanish.
    R,S = [A1.resultant(g,2) for g in (A2,V)]
    assert [bidegree(g) for g in (R,S)] == [(52,18),(130,44)]
    U,T = [univariate(F0.resultant(g,4)) for g in (R,S)]
    assert (U.degree(), T.degree()) == (58,154)
    assert U.gcd(T)//U.gcd(T).content() == univariate((v-1)**2*(v-3)**3*(psi*chi)**4)
    for f in (v-3,psi,chi):
        assert field_gcd(f,F0,R) == 1
    print('Zero branch. Degrees 58 154, gcd degree 21, three unit gcds in n.')

    # F != 0 and m != 1.
    V0,W0 = [exact(g,v**2*(m-1)) for g in (V,W)]
    D = k.resultant(l,2)
    factors = {bidegree(g):g for g,i in D.factor()[1]}
    small,large = factors[12,3],factors[37,14]
    assert D == -625*Qv**2*ell**3*small**2*large
    G,H = [exact(k.resultant(g,2),Qv**i) for g,i in [(V0,3),(W0,2)]]
    assert [bidegree(g) for g in (G,H)] == [(130,47),(120,43)]
    print('Nonzero branch. Two components (12,3) (37,14) and projections (130,47) (120,43).')
    for D, limits, degrees, expected, tests in [
        (small,(813,747),(441,397),(psi*chi)**6,(psi,chi)),
        (large,(2901,2669),(1476,1330),(v-1)**14*(v-3)**14*(psi*chi)**12*delta**2,
         (v-3,psi,chi,delta))
    ]:
        R,S = [interpolate(D,g,N) for g,N in zip((G,H),limits)]
        assert (R.degree(),S.degree()) == degrees
        check_digest(R)
        check_digest(S)
        d = R.gcd(S)
        assert d//d.content() == univariate(expected)
        print('Degrees',*degrees,'gcd degree',d.degree())
        for f in tests:
            z = field_gcd(f,D,G,H)
            if f == delta:
                assert z == Q(n)+(16*Q(u)**2-8)/3
                assert not (Q(swap(Y))-(2*Q(u)-1)*z) % Q(swap(delta))
            else:
                assert z == 1
    print('Five unit gcds in n. The last linear gcd forces y=0. Endpoint 1 excluded.')


if __name__ == '__main__':
    main()
