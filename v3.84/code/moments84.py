"""Exact checks for the normalized singleton equation in GST v3.84."""

from rebuild import ROOT  # Apply the common address-space limit before loading SymPy.
import sympy as sp

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

x, r, z, w, j, t = sp.symbols("x r z w j t")
p2, p3, p4 = sp.symbols("p2 p3 p4")
variables = (x, p2, p3, p4)
S = x + 4


def same(left, right):
    assert sp.cancel(left - right) == 0, (left, right)


def outside_moments():
    """Use the monic polynomial of four centered deviations to reduce powers."""
    u = sp.symbols("u1:4")
    u = (*u, -sum(u))
    direct = [sum(a**k for a in u) for k in range(7)]
    assign = dict(zip(variables[1:], direct[2:5]))
    e2, e3, e4 = -p2/2, p3/3, p2**2/8 - p4/4
    monic = t**4 + e2*t**2 - e3*t + e4
    same(monic.subs(assign), sp.prod(t - a for a in u))
    powers = [sp.Integer(4), sp.Integer(0), p2, p3, p4]
    for k in (5, 6):
        powers.append(sp.expand(-e2*powers[k-2] + e3*powers[k-3] - e4*powers[k-4]))
        same(powers[k].subs(assign), direct[k])
    same(powers[5], 5*p2*p3/6)
    same(powers[6], 3*p2*p4/4 + p3**2/3 - p2**3/8)
    return powers


def normalized_system(powers):
    """Compute the field on one distinguished value and the outside moments."""
    def total(poly):
        # Sum over the four deviations by replacing each monomial t^k by p_k.
        return sum(c*powers[k] for (k,), c in sp.Poly(poly, t).terms())

    def power_sum(k, center=0):
        return sp.expand((x-center)**k + total((1+t-center)**k))

    U = sp.expand(S**3 - 6*S*power_sum(2) + 8*power_sum(3))
    y2, y3, y4, y5 = (10**k * power_sum(k, S/5) for k in range(2, 6))
    phi8 = sp.expand((30*y4 - 7*y2**2)/80000)
    Q = sp.expand((240*S**3*y2 - 720*S**2*y3 + 129*S*y2**2
                   - 450*S*y4 - 86*y2*y3 + 180*y5)/1200000)

    # Dividing all five values by the outside mean cancels the linear term.
    v = sp.Symbol("v")

    def cubic(y):
        return 4*y**3 - 3*S*y**2 + v*y + w*U

    mean = total(cubic(1+t))/4
    B = 4 - 3*S + w*U + (12-3*S)*p2/4 + p3
    same(mean, B + v)
    X = sp.expand(cubic(x) - x*mean)
    dt = sp.expand(cubic(1+t) - (1+t)*mean)
    lam = 12 - 6*S - B
    same(dt, lam*t + (12-3*S)*(t**2-p2/4) + 4*(t**3-p3/4))
    same(total(dt), 0)
    field = [X]
    for k in (2, 3, 4):
        derivative = sp.expand(k*total(t**(k-1)*dt))
        same(derivative, k*(lam*powers[k] + (12-3*S)*(powers[k+1]-p2*powers[k-1]/4)
                            + 4*(powers[k+2]-p3*powers[k-1]/4)))
        field.append(derivative)
    assert all(not f.has(v) for f in field)
    return U, Q, phi8, sp.Matrix(field)


def determinants(U, Q, phi8, field):
    point = {x: r, p2: 0, p3: 0, p4: 0}
    H = r**2 - 4*r + 8
    G = r**2 - 10*r + 11
    same(U.subs(point), 3*r*H)
    same(Q.subs(point), r*(r-1)**2*G)
    same(phi8.subs(point), (r-1)**4)
    same(field[0].subs(point), (r-1)*(r*(r-8) - 3*w*r*H))

    # Take derivatives with w and j held fixed, then evaluate at the point.
    J = Q**2 - j*U**2*phi8
    D = field.jacobian(variables)
    dJ = sp.Matrix([J]).jacobian(variables)
    point.update({w: (r-8)/(3*H), j: G**2/(9*H**2)})
    for f in (*field, J):
        same(f.subs(point), 0)
    D = D.subs(point).applyfunc(sp.factor)
    dJ = dJ.subs(point).applyfunc(sp.factor)
    assert D.is_upper
    same(D[0, 0], -r*(r-1)*(r**2-16*r+24)/H)
    for k in (2, 3, 4):
        same(D[k-1, k-1], -k*(r-4)*(r-1))

    # For a leading direction ending at coordinate k, replace the last row
    # of the eigenvalue equations by the differential of the constraint.
    out = []
    for k in range(1, 5):
        rows = D[:k, :k] - D[k-1, k-1]*sp.eye(k)
        rows[k-1, :] = dJ[:, :k]
        value = sp.factor(rows.det(method="domain-ge"))
        at_four = value.subs(r, 4)
        assert at_four.is_rational and at_four != 0
        out.append(value)
    return out


def certify(values):
    # Entries specify the scalar, denominator exponent and numerator factors
    # after clearing H (2H for the even indices) and changing variables.
    f2 = 13*z**2 + 80*z - 32
    f6 = 16*z**6 - 139*z**5 - 464*z**4 + 4210*z**3 + 11948*z**2 + 14656*z + 1152
    f7 = (48*z**7 - 206*z**6 - 2981*z**5 + 10097*z**4 + 87906*z**3
          + 184174*z**2 + 184352*z - 7360)
    cases = [
        (-93312, 10, [(z, 4), (z-8, 1), (z+1, 2), (z+2, 1), (f2, 1)]),
        (248832, 12, [(z, 3), (z-8, 2), (z+1, 4), (4*z+13, 1), (f2, 1)]),
        (746496, 13, [(z, 3), (z+1, 1), (z+2, 1), (f2, 1), (f6, 1)]),
        (17915904, 14, [(z, 3), (z+1, 2), (f2, 1), (f7, 1)]),
    ]
    H = r**2 - 4*r + 8
    radius = 14
    assert len(values) == len(cases)
    factors = set()
    for k, (value, (scalar, exponent, parts)) in enumerate(zip(values, cases), 1):
        cleared = sp.cancel(value * H * (2 if k % 2 == 0 else 1))
        assert cleared.is_polynomial(r)
        transformed = cleared.subs(r, 4*(1+z)/(4+z))
        same(transformed, scalar*sp.prod(f**m for f, m in parts)/(4+z)**exponent)
        factors.update(f for f, _ in parts)
    print("Four determinants are nonzero at r=4. All four transformed factorizations agree.")

    # After division by |z|^degree the bound for the lower terms decreases
    # with |z|. Strict dominance at 14 therefore excludes the entire exterior.
    for f in sorted(factors, key=sp.default_sort_key):
        poly = sp.Poly(f, z, domain=sp.ZZ)
        leading = abs(poly.LC())*radius**poly.degree()
        rest = sum(abs(poly.nth(k))*radius**k for k in range(poly.degree()))
        assert leading > rest
        if poly.degree() > 1:
            print(f"Degree {poly.degree()} at radius {radius}: {leading} > {rest}.")
    print(f"All {len(factors)} distinct factors have every root in |z| < {radius}.")


def main():
    moments = outside_moments()
    system = normalized_system(moments)
    print("Four centered values, moments through degree six and normalized field verified.")
    values = determinants(*system)
    print("Singleton equilibrium, invariant constraint and triangular Jacobian verified.")
    certify(values)


if __name__ == "__main__":
    main()
