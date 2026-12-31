"""Exact checks for the two symmetric forms, conic and residue bound in GST v3.84."""

from rebuild import ROOT  # Apply the common address-space limit before loading SymPy.
import sympy as sp

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def same(left, right):
    assert sp.cancel(left - right) == 0, (left, right)


def forms(values):
    """Equations (4) and (16) on five symbolic coordinates."""
    assert len(values) == 5
    S = sum(values)
    U = S**3 - 6*S*sum(x**2 for x in values) + 8*sum(x**3 for x in values)
    y2, y3, y4, y5 = (sum((10*x-2*S)**k for x in values) for k in range(2, 6))
    Q = (240*S**3*y2 - 720*S**2*y3 + 129*S*y2**2
         - 450*S*y4 - 86*y2*y3 + 180*y5)/1200000
    phi = (30*y4 - 7*y2**2)/80000
    return U, Q, phi


def directions():
    # An arbitrary perturbation tests every direction at the pair.
    t = sp.Symbol("t")
    E = (1, 1, 0, 0, 0)
    Z = sp.symbols("Z1:6")
    for expr, order in zip(forms([e+t*z for e, z in zip(E, Z)]), (2, 3, 2)):
        for _ in range(order):
            same(expr.subs(t, 0), 0)
            expr = sp.diff(expr, t)
        # This particular direction attains the claimed order.
        value = expr.subs(t, 0).subs(dict(zip(Z, (1, 2, 3, 5, 7))))
        assert value.is_rational and value != 0
    print("Pair direction: U, Q and phi have orders 2, 3 and 2.")

    a, z = sp.symbols("a z")
    I = 3*(a**2 - 4*a*z + 8*z**2)
    J = a**2 - 10*a*z + 11*z**2
    L0 = z*(a-8*z)
    U, Q, phi = forms([a, z, z, z, z])
    same(U, a*I)
    same(Q, a*(a-z)**2*J)
    same(phi, (a-z)**4)
    same(I + 6*L0, 3*(a-4*z)*(a+2*z))
    print("Singleton direction: all three evaluations and I + 6 L0 verified.")
    return a, z, I, J, L0


def norm(w, j):
    return (72*j + 405*w**2 + 198*w - 1)**2 - (108*w + 21)**2*j


def conic(a, z, I, J, L0):
    w, q = sp.symbols("w q")
    L = 72*q**2 - 108*q*w - 21*q + 405*w**2 + 198*w - 1
    point = {w: L0/I, q: J/I}
    same(I**2 * L.subs(point), 0)
    same(L * L.subs(q, -q), norm(w, q**2))
    basis = (a**2, a*z, z**2)
    change = sp.Matrix([[sp.Poly(f, a, z).coeff_monomial(m) for m in basis]
                        for f in (L0, J, I)])
    assert change.det() == -135
    assert sp.gcd(L0, I) == 1
    print("Conic and sign product verified. Quadratic basis determinant -135. L0 and I coprime.")

    # Homogeneous tests also cover the parameter [1:0].
    same(sp.diff(L, w).subs(point), 162*(a-3*z)*(a+2*z)/(I/3))
    same(108*L0 + 21*I, 9*(7*a**2 - 16*a*z - 40*z**2))
    # Each exceptional fiber condition has at most two parameter values.
    exceptional = (J, 108*L0 + 21*I, (a-3*z)*(a+2*z))
    product = sp.prod(exceptional)
    assert product.subs({a: 1, z: 0}) != 0
    poly = sp.Poly(product.subs(z, 1), a)
    assert poly.degree() == 6 and poly.is_sqf
    # Check the critical points of w and q separately in the chart z=1.
    H = a**2 - 4*a + 8
    same(sp.diff((L0/I).subs(z, 1), a), -(a**2-16*a+24)/(3*H**2))
    same(sp.diff((J/I).subs(z, 1), a), 2*(a-3)*(a+2)/H**2)
    print("Both derivatives, the partial derivative of the conic and six exceptional values verified.")


def collisions():
    """Equations (38)-(40), with the repeated value translated to zero."""
    z, r, y = sp.symbols("zeta r y")
    values = (0, 0, 0, z, 1)
    a0 = r/z
    b0 = -a0*(1+z)
    residues = [a0*(x-sum(values))/2 - 2*b0/3 for x in values]
    scaled = [sp.cancel(6*k/a0) for k in residues]
    assert scaled == [1+z, 1+z, 1+z, 1+4*z, 4+z]
    pairs = [(values[i], values[k]) for i in range(5) for k in range(i+1, 5)]
    same(sum(r for x, v in pairs if x == v), 3*r)
    same(a0*sum((x-v)**2 for x, v in pairs), r*(4*(z+1/z)-2))
    U, Q, phi = map(sp.factor, forms(scaled))
    same(U, 24*(z+1)*(4*z**2-z+4))
    same(phi, 81*(z-1)**2*(z**2+z+1))
    same(Q, -9*(z+1)*z**2*(52*y**2+69*y-358).subs(y, z+1/z))

    # In (14) both K_i and Delta have simple poles. Their derivative
    # terms at order -3 cancel. The remaining term scales cubically.
    x, v = scaled[-2:]
    W = x*v*(4*(x+v)-3*sum(scaled))
    w = -(4*y+17)/(6*(4*y-1))
    j = (52*y**2+69*y-358)**2/(576*(y-2)*(y+1)*(4*y-1)**2)
    same(W/U, w.subs(y, z+1/z))
    same(Q**2/(phi*U**2), j.subs(y, z+1/z))
    print("Three-value collision: excess, residue sum, scaled tuple and both ratios verified.")

    f = (9984*y**6 - 373008*y**5 + 2838344*y**4 - 1595609*y**3
         - 39883206*y**2 + 115751860*y - 93322504)
    same(norm(w, j), -81*f/(64*(y-2)**2*(y+1)**2*(4*y-1)**4))
    poly = sp.Poly(f, y, domain=sp.ZZ)
    radius = 45
    lead = abs(poly.LC())*radius**poly.degree()
    rest = sum(abs(poly.nth(i))*radius**i for i in range(poly.degree()))
    assert (lead, rest) == (82904796000000, 80700916733479)
    assert lead > rest and 4*radius + 2 == 182 <= 61*3
    print(f"Degree six elimination verified. At radius {radius}: {lead} > {rest}.")
    print("Every root has modulus below 45. The residue lower bound is at least -61 times the excess.")


if __name__ == "__main__":
    conic(*directions())
    collisions()
