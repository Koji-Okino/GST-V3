"""Exact checks for recovery from a disjoint triple at real multiplicity two."""
import limit
import sympy as sp


def run():
    k, u, v, a, b, z, r, w = sp.symbols("k u v a b z r w")
    Lp, Up, Rp = sp.symbols("Lprime Uprime Rprime")
    Jp = 6*k*(Up-Rp) - 9*Lp
    assert sp.cancel(8*(Up-Rp) - 12*Lp/k - 4*Jp/(3*k)) == 0
    S = (2*k*k + (2*u+v)*(u+2*v))/4
    T = (4*k-3*u)*(4*k-3*v) - 4*S
    assert sp.expand(T - 2*(7*k*k-6*k*(u+v)-(u-v)**2)) == 0
    T = (4*k-3*u)*(-4*k-3*v) - 4*S
    assert sp.expand(T + 2*(3*k-u+v)**2) == 0
    obstruction = (7*k*k-(u-v)**2)**2 - 36*k*k*(u+v)**2
    assert sp.expand((obstruction+64*k*k*S).subs(v,u-3*k)) == 0

    t, s, p, q, h, c = sp.symbols("t s p q h c")
    A = h*(1-t/s)+p*r*t*(t-s)+q*w*t/s
    rev = sp.cancel(t**2*A.subs(t,1/t))
    for poly, point, expected in (
        (A, 0, -1/s - s*p*r/h + q*w/(s*h)),
        (rev, 0, -s - h/(s*p*r) + q*w/(s*p*r)),
        (A, s, 1/s - h/(s*q*w) + s*p*r/(q*w)),
    ):
        assert sp.cancel((poly.diff(t)/poly).subs(t,point)-expected) == 0

    x, y, i, j, d, e = sp.symbols("X Y Z W D Dbar")
    H = 2*(a*y*y+b*x*x) - 3*u*x*y - d*i*j
    I = 2*(r*j*j+w*i*i) - 3*v*i*j - 4*e*x*y
    matrix = sp.hessian(H+z*I,(x,y,i,j))/2
    assert sp.expand(16*matrix.det() -
                     (16*a*b-(3*u+4*z*e)**2)*(16*z*z*r*w-(d+3*z*v)**2)) == 0
    # At a chosen plane node the nonzero target c gives a*y=c*x.
    # The complementary target is g, with c*g=a*b and 3*u=2*(c+g).
    g = sp.symbols("g")
    node = 2*(a*y*y+b*x*x)-2*(c+g)*x*y
    assert sp.expand(c*c*node - 2*(a*y-c*x)*(c*c*y-b*c*x) - 2*c*(a*b-c*g)*x*y) == 0
    print("D: derivative, three local rows, plane interpolation and pencil identities verified.")


if __name__ == "__main__":
    run()
