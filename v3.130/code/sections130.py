"""Extra checks of (49)-(52) by integer determinants and forward differences."""
import limit
from flint import fmpz_mat, fmpz_poly
from rank130 import F, G, H, L, D, P, Q, J, K, t, w, R, exact

x = fmpz_poly([0, 1])


def coefficients(a):
    assert a.degrees()[0] == 2
    return [sum(c*t**i*w**j*R**k for (l,k,i,j),c in a.terms() if l==r)
            for r in range(3)]


def minor(u, v, i, j):
    return u[i]*v[j]-u[j]*v[i]


def triple(u, v, y):
    return sum(u[i]*minor(v,y,(i+1)%3,(i+2)%3) for i in range(3))


def section(a, s, degree):
    assert a.degrees()[:2] == (0, degree)
    out = [fmpz_poly() for _ in range(degree+1)]
    for (_,k,i,j),c in a.terms():
        out[int(k)][int(j)] += c*s**int(i)
    assert out[-1]
    return out


def sylvester(a, b, y):
    rows = []
    for u, count in ((a,len(b)-1), (b,len(a)-1)):
        coeffs = [v(y) for v in u]
        rows.extend([0]*i+coeffs+[0]*(count-i-1) for i in range(count))
    return rows


def interpolate(value, bound):
    # Newton expansion at 0, ..., bound. Check one negative node as well.
    values = [value(i) for i in range(bound+1)]
    out, basis, fac = fmpz_poly(), fmpz_poly([1]), 1
    for k in range(bound+1):
        c, rem = divmod(values[0], fac)
        assert rem == 0
        out += basis*c
        basis *= x-k
        fac *= k+1
        values = [b-a for a,b in zip(values, values[1:])]
    assert out(-1) == value(-1)
    return out


def verify():
    a,b,c,d = map(coefficients, (F,G,H,L))
    # Quadratic resultant via the two-by-two Bezout matrix.
    res = minor(c,d,0,2)**2-minor(c,d,0,1)*minor(c,d,1,2)
    m = t*w-1
    f = exact(triple(a,c,d), P*J*K*m**2*(t-1))
    h = exact(res, m*P*Q*J**2*K**2)
    k1,k2 = [exact(triple(a,b,y), (t-1)*(w-1)*m**2) for y in (c,d)]
    assert [p.degrees()[3] for p in (f,h,k1,k2)] == [13,14,20,21]
    for s in (-3,11,17):
        u,v = section(f,s,8),section(h,s,8)
        g,j = section(k1,s,11),section(k2,s,10)
        phi = (2-s*x)*(s*(s-2)**2+x*(x-2)**2)-2*(s-2)*(x-2)
        def cleared(row):
            n = len(row)-1
            return sum(p*(2-x)**i*(s-2)**(n-i) for i,p in enumerate(row))
        assert cleared(section(D,s,2)) == phi
        assert all(cleared(row)%phi == 0 for row in (u,v))
        E = interpolate(lambda y: fmpz_mat(sylvester(u,v,y)).det(), 216)
        divisor = (s**3*x**2*(s-1)**22*(x-1)**8*(s*x-2)**3*(s*x-1)**9
                   *((s*x)**2-3*s*x+1)**24*phi**2)
        B0 = exact(E, divisor)
        B1 = interpolate(lambda y: fmpz_mat(sylvester(g,j,y)).det(), 431)
        def subdet(y):
            return fmpz_mat([r[1:] for r in sylvester(u,v,y)[:-1]]).det()
        B2 = interpolate(subdet, 202)
        deg = tuple(p.degree() for p in (E,B0,B1,phi,B2))
        gcd = (B0.gcd(B1).degree(), phi.gcd(B2).degree())
        assert deg == (183,105,365,4,180) and gcd == (0,0)
        print('t =',s,'degrees E,B0,B1,Phi,B2',deg,'gcd degrees',gcd,flush=True)


if __name__ == '__main__':
    verify()
