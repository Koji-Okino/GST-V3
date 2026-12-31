"""Endpoint curve and the bound for all directions with one fixed endpoint."""
from directions146 import T, S
from scale146 import (u, v, w, h1, ell, a, b, z, coeff, exact, get, phi, psi,
                      chi, primitive_equal, r, t)


def resultant(F, G):
    # Exact integer Newton interpolation in u at consecutive balanced nodes.
    m, n = F.degrees()[2], G.degrees()[2]
    N = m*G.degrees()[0] + n*F.degrees()[0]
    assert N == 274
    points = [i-N//2 for i in range(N+1)]
    vals = []
    for k in points:
        A, B = F.subs({'u':k}), G.subs({'u':k})
        assert A.degrees()[2] == m and B.degrees()[2] == n
        vals.append(A.resultant(B,2))
    coeffs = []
    for i in range(N+1):
        coeffs.append(vals[0])
        vals = [(b-a)//(i+1) for a,b in zip(vals,vals[1:])]
    # Divided differences of an integer polynomial at integer points
    # are integers, as follows by successive monic Newton division.
    Z = coeffs[-1]
    for i in reversed(range(N)):
        Z = Z*(u-points[i])+coeffs[i]
    # Two fresh nodes outside the interpolation grid.
    for k in (-138,138):
        A, B = F.subs({'u':k}), G.subs({'u':k})
        assert A.degrees()[2] == m and B.degrees()[2] == n
        assert Z.subs({'u':k}) == A.resultant(B,2)
    print("Newton interpolation at 275 nodes. Direct checks at -138 and 138.")
    return Z


def main():
    D = resultant(T,S)
    assert D.degrees()[:2] == (189,189)
    B6 = phi*psi*chi
    F = exact(D, (B6*B6.compose(v,u,w,r,t))**5)
    factors = F.factor()[1]
    assert all(f.degrees()[0] == f.degrees()[1] for f,k in factors)
    assert sorted((f.degrees()[0],k) for f,k in factors) == [
        (1,1),(4,2),(4,2),(4,2),(6,1),(6,5),(19,1),(79,1)]
    print("Endpoint resultant bidegree 189 189. Eight distinct mixed factors.")
    Z0 = exact(coeff(z,0),w)
    L0 = get(Z0,2,2)*h1 - get(h1,2,2)*Z0
    L1 = exact(coeff(a,0)*coeff(b,1)-coeff(a,1)*coeff(b,0),w**2)
    bounds = []
    # Homogeneous gcd degree at each of the exceptional components.
    for f, k in factors:
        n = f.degrees()[0]
        if n == 1:
            primitive_equal(f,u-v)
            assert not T.subs({'w':1})%f and not S.subs({'w':1})%f
        if n not in (4,6):
            continue
        linear, m = {(6,1):(L0,1), (4,2):(L1,2), (6,5):(ell,3)}[(n,k)]
        assert linear.degrees()[2] == 1 and get(linear,2,1)%f
        assert not h1.resultant(linear,2)%f
        for P in (T,S):
            for j in range(m):
                assert not P.resultant(linear,2)%f
                P = P.derivative(2)
        # The homogeneous gcd degree is no larger than m.
        # At u=2 reduction modulo the irreducible f(2,v) gives the rank.
        g = f.subs({'u':2})
        assert g.degrees()[1] == n and len(g.factor()[1]) == 1 and g.factor()[1][0][1] == 1
        from unit145 import span
        # Build the Sylvester span through degree ten over Q[v]/(g).
        assert (T.subs({'u':2})%g).degrees()[2] == 5
        assert (S.subs({'u':2})%g).degrees()[2] == 6
        rank = span(u-2,g,[T,S],h1**m,10)
        assert rank == n*(11-m)
        bounds.append((n,k,m,rank))
    print("Exceptional factors (degree, exponent, root order, rank)", sorted(bounds))
    print("Remaining bidegrees 19 and 79. At most 98 directions per endpoint.")


if __name__ == '__main__':
    main()
