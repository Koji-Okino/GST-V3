"""A residual surface on Sigma_1 after removal of the double threefold.

The auxiliary pair of hyperplanes witnesses 16 transverse intersections.
The cubic U_1(0) witnesses a simple normal zero at these points. All
differentiation precedes restriction, including to the hyperplanes.
"""
import limit
from sympy import Matrix, Poly, QQ, cancel, symbols
from plane115 import (R, T, z, U, V, A, B, O, J, H, F, N, X, Y, lam,
                      p0, q0, openchart, cubics, vanishes)


def check():
    x = symbols('x')
    center = {z: 0, R: 0, T: 0, U: 0, V: 0, F: 0, N: 0, O: 0,
              A: 1, B: x, H: x/(1-x), J: -x/(1-x)}
    nine = cubics()
    assert vanishes([g.xreplace(center) for g in openchart+nine])
    assert vanishes([lam.xreplace(center)-2*x/(1-x),
                     p0.xreplace(center)-1/(x-1),
                     q0.xreplace(center)+x**2/(x-1)])
    rows = openchart[:3]+openchart[4:]
    cols = [R, T, z, U, V, F, N, O, H, J]
    jac = Matrix(rows).jacobian(cols).xreplace(center)
    rho = X*Y*(2*x**2-3*x+1)+X*(2*x**2-x-3)+Y*x
    pi = X*Y*(x**2-3*x+2)-X*x**2+Y*(3*x**3+x**2-2*x)
    # The signed-minor vector spans the kernel wherever its first entry
    # is nonzero. Its second/first ratio is dp/dr.
    mr = jac[:, 1:].det(method='domain-ge')
    mp = -jac[:, [0]+list(range(2, 10))].det(method='domain-ge')
    assert vanishes([mr+8*Y**2*x**5*rho/(x-1)**3,
                     mp+8*X*Y*x**4*pi/(x-1)**3])
    line = Matrix([nine[0]]).jacobian(cols).xreplace(center)
    det = jac.col_join(line).det(method='domain-ge')
    D = X*pi**2-Y*x**4*rho**2
    leading = p0.xreplace(center)*cancel(mp/mr)**2+X/Y*q0.xreplace(center)
    assert cancel(leading-X*D/(Y**2*x**2*rho**2*(x-1))) == 0
    print('Sigma_1: 19 identities, two signed minors and residual equation verified.')
    # On Sigma_1 these hyperplanes eliminate X,Y without division.
    pair = {X: 2+3*x+5*x/(1-x), Y: 7+11*x+13*x/(1-x)}
    def poly(t):
        return Poly(t, x, domain=QQ)
    e = poly(cancel((x-1)**3*D.xreplace(pair)))
    assert e.degree() == 16 and e.LC()==-47916 and e.TC()==-1568
    assert e.gcd(e.diff()).is_one
    for h in [x, x-1, X, Y, rho, pi, mr, mp, det]:
        for part in cancel(h.xreplace(pair)).as_numer_denom():
            assert e.gcd(poly(part)).is_one
    print('Coefficients in descending order:', *e.all_coeffs())
    print('Sixteen simple roots, all in the chart, all normal cubic derivatives nonzero.')
    print('Residual surface degree at least 16, weight 1, extra removal at least 16.')
    return e.degree()


if __name__ == '__main__':
    check()
