"""Check the four-point moment identities used in the six-point fiber proof."""
from math import comb
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError("Run without -O or -OO.")
limit = Path(__file__).resolve().with_name("limit.py")
if limit.is_file():
    run_path(str(limit))

import sympy as sp


def check_fiber():
    a, D, Z, s, v, d = sp.symbols("a D Z s v d")
    b, w, g = 1-a, a*(1-a), 1-2*a
    A, B = d+b*(s-v), d-a*(s-v)
    z = s+v
    xs, ys = (d+2*b*s, -d+2*b*v), (d-2*a*s, -d-2*a*v)

    def moment(k, z0, A2, B2):
        return sum(comb(k, 2*i)*(a*(b*z0)**(k-2*i)*A2**i
                               + b*(-a*z0)**(k-2*i)*B2**i)
                   for i in range(k//2+1))

    for k in range(9):
        f = moment(k, z, A**2, B**2)
        direct = (a*sum(x**k for x in xs) + b*sum(y**k for y in ys))/2
        assert sp.expand(f-direct) == 0
        assert sp.expand(sp.diff(direct, s).subs(s, 0)) == 0
        if k == 2:
            assert sp.expand(f-d**2-2*w*(s**2+v**2)) == 0
    print("Four positions and collision derivative: 9 weights (0 to 8)")

    q = [sp.expand(moment(k, 1, -w+b*D, -w-a*D)) for k in range(9)]
    C = D**2+6*g*D+1-8*w
    assert q[2] == 0
    assert sp.expand(q[3]-w*(g+3*D)) == 0
    assert sp.expand(q[4]-w*C) == 0
    assert sp.expand(sp.discriminant(C, D)-16*(2-7*w)) == 0
    assert sp.expand(9*C.subs(D, -g/3)+4*(2+w)) == 0
    jac = sp.Matrix([Z**3*q[3], Z**4*q[4]]).jacobian((Z, D)).det()
    assert sp.expand(jac - w*Z**6*(3*q[3]*sp.diff(C,D)-4*C*sp.diff(q[3],D))) == 0
    print("Fiber equations, discriminant, cubic exclusion and Jacobian: OK")

    def row(f):
        r = sp.rem(sp.Poly(f, D, domain=sp.ZZ[a]), sp.Poly(C, D, domain=sp.ZZ[a]))
        return r.nth(0), r.nth(1)

    L = a**3*(a-2)*(a-1)**3*(a+1)*(2*a-1)*(7*a**2-7*a+2)
    U = (2*a-1)**2*(3*a-2)*(3*a-1)
    for i, (f1, f2, expected) in enumerate([
        (q[3]**2, q[6], 16*L),
        (q[3]*q[5], q[8], -64*L*U),
        (q[3]*q[7], q[5]**2, -128*L*U*a*(a-2)*(a-1)*(a+1)),
    ]):
        r1, r2 = row(f1), row(f2)
        assert sp.expand(r1[0]*r2[1]-r1[1]*r2[0]-expected) == 0
        print("Determinant", i+1, "in degrees", (6, 8, 10)[i], "OK")

    t = sp.Symbol("t")
    lower = (1+t**5+t**6+t**7+t**8+t**10)/((1-t**2)*(1-t**3)*(1-t**4))
    upper = (1+t)*(1/(1-t**2)+t**4/(1-t**2)**3)-t
    assert sp.cancel(lower-upper) == 0
    print("Hilbert series identity: OK")


if __name__ == "__main__":
    check_fiber()
