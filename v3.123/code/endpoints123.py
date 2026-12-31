"""Exact endpoint checks for length-three scale fibers over C."""
from sympy import QQ, Poly, groebner, expand
from sympy.polys.fields import field

if not __debug__:
    raise RuntimeError("Run without -O or -OO.")


def check_coefficients():
    """Compare the bivariate input identities with the quotient definitions."""
    from cubics122 import (u, v, p, q, x, y, r, a, b, c, d, h, j, Z,
                           ell, G, J, relation)
    K = (1+u*u)*x+(1-2*u)*p
    a0 = (u*u-1)*p*p+2*u*(1-u)*p*x-x*x
    b0 = (v*v-1)*q*q+2*v*(1-v)*q*y-y*y
    a1 = -p*p*q*u*u+2*p*u*u*x*y+v*v*x*x*y
    b1 = -p*q*q*v*v+2*q*v*v*x*y+u*u*y*y*x
    h1 = a0+b0+2*((u*u+v*v)*x*y-(u+v)*p*q+p*y+q*x)
    j1 = 2*p*q*v-(b0+y*y)-2*q*x-2*v*v*x*y+x*x
    equations = [
        (a0*c.coeff(r,1)-a1*c.coeff(r,0))+
        p*x*x*(v*v*y*(u-1)*(p*(u+1)-2*u*x)+u*u*(2*x*y-p*q)),
        a-a0-r*a1, b-b0-r*b1,
        c-x*x*(1-r*v*v*y), d+b+y*y*(1-r*u*u*x),
        h+K-r*h1, j.coeff(r, 1)-j1,
        ell-K-p-q+2*x+2*y,
        Z-h*(j+ell)+ell*r*(b-a), Z.coeff(r, 0)-K*(p-2*x),
        G.coeff(r, 0)+K*(x-p)*(u-1)*((u+1)*(x*x+p*p)-(3*u+1)*x*p),
        J.coeff(r, 0)-K*(y-q)*(v-1)*((v+1)*(y*y+q*q)-(3*v+1)*y*q)
        -K*relation*y*y,
    ]
    assert all(expand(z) == 0 for z in equations)
    print("Polynomial identities over ZZ:", len(equations))


R, A, B = field("A B", QQ)
s, t = A.as_expr(), B.as_expr()


def endpoint(i, z):
    u, X = [(1, z), (z, 1), (-(z*z-z+1)/(z*z-3*z+1), z)][i]
    u, X = R(u), R(X)
    K = (1+u*u)*X+1-2*u
    a = (u*u-1)+2*u*(1-u)*X-X*X
    assert a*(1-2*X) == X*X*K
    W = R(1).numer
    for term in [u, X, K, 1-2*X] + ([X-1] if i != 1 else []):
        W *= term.numer*term.denom
    assert W
    return u, X, K, a, W


def remove_units(poly, units):
    while poly:
        divisor = poly.gcd(units)
        if divisor.total_degree() == 0:
            break
        poly = poly.exquo(divisor)
    return poly


def verify(i, k):
    u, X, K, a, W = endpoint(i, A)
    v, Y, H, b, V = endpoint(k, B)
    q = K/H
    ell = K+1-2*X+q*(1-2*Y)
    C = -q*v*v*Y
    D = -u*u*X
    a1 = q*(-u*u+2*u*u*X*Y+v*v*X*X*Y)
    b1 = q*q*(-v*v+2*v*v*X*Y+u*u*Y*Y*X)
    b0 = q*q*b
    h1 = a+b0+2*q*((u*u+v*v)*X*Y-u-v+X+Y)
    j1 = 2*q*v-b0-q*q*Y*Y-2*q*X-2*q*v*v*X*Y+X*X
    cases = [
        (a1/a+h1/K, b1/b0+h1/K, q*(1-2*Y)*D-(2*X-1)*C-h1, (2*X-1)*C),
        (a1/a-C, b1/b0-D, h1, R(0)),
    ]
    def poly(f):
        return Poly(f.as_expr(), t, s, domain=QQ)
    units = poly(W*V*ell.numer)
    assert units
    for case, (f, g, e, U1) in enumerate(cases):
        values = [f, g, e, K*(j1-U1)+ell*(b0-a)]
        equations = []
        for val in values:
            assert remove_units(poly(val.denom), units).total_degree() == 0
            eq = remove_units(poly(val.numer), units)
            if eq:
                equations.append(eq.as_expr())
        basis = groebner(equations, t, s, order="lex", domain=QQ)
        assert basis and not basis[-1].has(t)
        z = remove_units(Poly(basis[-1], s, domain=QQ),
                         Poly(W.as_expr(), s, domain=QQ)).sqf_part().monic()
        if (i, k, case) == (2, 2, 0):
            assert z.as_expr() == s*s-s-1
            final = groebner(equations+[z.as_expr()], t, s, domain=QQ)
            assert list(final) == [t-s, s*s-s-1]
            print((i, k, case), "B=A, A^2-A-1=0")
        else:
            assert z.as_expr() == 1
            print((i, k, case), "1")


if __name__ == "__main__":
    check_coefficients()
    for i in range(3):
        for k in range(i, 3):
            if (i, k) != (1, 1):
                verify(i, k)
