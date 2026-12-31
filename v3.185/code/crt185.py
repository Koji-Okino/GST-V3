"""Second exact check of (50)-(62) starting at the parametrization (54).

This script shares the geometry, including (58), with paired185.py.
It computes kernels by direct substitution and tests rank with minors.
It recovers K by Chinese remainders and compares coefficients in (59).
The final determinants use arithmetic in a multivariate integer ring.
"""
from pathlib import Path
from runpy import run_path

run_path(str(Path(__file__).resolve().with_name("limit.py")))

from functools import reduce
from itertools import combinations, islice, product

from sympy import Matrix, Poly, QQ, ZZ, cancel, expand, field, ring, symbols
from sympy.polys.matrices import DomainMatrix


def determinant(rows):
    """A 3 by 3 determinant over a polynomial or rational function ring."""
    a, b, c = rows
    return sum(a[i] * (b[j] * c[k] - b[k] * c[j])
               for i, j, k in ((0, 1, 2), (1, 2, 0), (2, 0, 1)))


def common_factor(entries):
    return reduce(lambda f, g: f.gcd(g), entries).monic()


def verify_kernels(records, u_expr, d_expr, source):
    """Recover a,b over Q(t) and check all four given polynomial vectors."""
    functions, t = field("t", QQ)
    u, d = map(functions.from_expr, (u_expr, d_expr))
    _, a, b = ring("a,b", functions)
    indices = range(3)
    # Store the five Hankel entries in order. In (46) take c=-1.
    r = [-1/d, functions.zero, functions.zero, functions.zero, -u]
    w = [(u + u**j/d)/(u-1)**2 for j in range(5)]
    column = [d, -u-d, functions.one]
    z = [functions.one, functions.zero, -u]

    def hankel(entries):
        return [[entries[i+j] for j in indices] for i in indices]

    def subtract(left, right):
        return [v-w0 for v, w0 in zip(left, right, strict=True)]

    # Impose QC=Z-(R+W)C from (50) using (47).
    q = [a, b]
    for i in indices:
        target = z[i] - sum((r[i+j]+w[i+j])*column[j] for j in indices)
        q.append(target + (u+d)*q[-1] - d*q[-2])

    g0, g1, g2 = [determinant(hankel(row))
                  for row in (q, subtract(r, q), subtract(w, q))]
    # Cancel b^2 in the determinant equations. Check that the other
    # quadratic coefficients disappear too, then solve the 2 by 2 system.
    linear = [g1.coeff(b**2)*g - g.coeff(b**2)*g1 for g in (g0, g2)]
    assert all(sum(power) <= 1 for form in linear for power in form)
    (p, q0, s), (v, w0, y) = [
        (form.coeff(a), form.coeff(b), -form.coeff(1)) for form in linear
    ]
    delta = p*w0 - q0*v
    assert delta
    aa, bb = (s*w0-q0*y)/delta, (p*y-s*v)/delta
    assert delta == -(t-3)*(t+3)**5*(t*t+5)*(t*t+9)/(2*(t*t+15)**3)
    # At t^2=-5 the second Cramer numerator cannot vanish.
    assert (p*y-s*v).numer.gcd((t*t+5).numer) == 1
    assert aa.denom.monic() == ((t+3)**3*(t*t+5)).numer
    assert bb.denom.monic() == ((t+3)**2*(t*t+5)).numer
    assert all(not g.evaluate([(a, aa), (b, bb)]) for g in (g0, g1, g2))
    # Both parameter branches at u=d=-3 survive cancellation.
    divisor = (t*t+9).numer
    assert not (168*aa-360*bb+125).numer % divisor
    assert not (256*bb**2-128*bb+457).numer % divisor
    assert not (bb - (4 + 7*t)/16).numer % divisor

    q = [entry.evaluate([(a, aa), (b, bb)]) for entry in q]
    matrices = ([-f-g for f, g in zip(r, w, strict=True)], q, subtract(r, q), subtract(w, q))
    allowed = ((t-3)*(t+3)*(t*t+15)*(t*t+5)).numer
    for record, entries in zip(records, matrices, strict=True):
        # No poles at admissible t, including both branches at t^2=-9.
        assert all(not (allowed**elem.denom.degree()) % elem.denom for elem in entries)
        matrix = hankel(entries)
        coefficients = Poly(record, source).all_coeffs()[::-1]
        vector = [functions.from_expr(v0) for v0 in coefficients]
        assert len(vector) == 3
        assert common_factor([v0.numer for v0 in vector]) == 1
        assert all(not sum(row[j]*vector[j] for j in indices) for row in matrix)
        # A nonzero kernel vector and a nonvanishing minor give rank two.
        pairs = list(combinations(indices, 2))
        minors = [matrix[i][k]*matrix[j][l]-matrix[i][l]*matrix[j][k]
                  for (i,j), (k,l) in product(pairs, repeat=2)]
        assert common_factor([minor.numer for minor in minors]) == ((t-3)**2).numer
    print("Four primitive kernel vectors and rank two verified.")


def phi(t):
    return 289*t**4 + 688*t**3 + 492*t**2 - 192*t - 189


def recover_matrix(t, x, u, d, central, records):
    """Recover the cubic via a Chinese remainder projector in Q(t)[x]."""
    def polynomial(form):
        return Poly(form, x, domain=QQ.frac_field(t))

    first, second, third, fourth = map(polynomial, records)
    modulus = first*second
    projector = first*first.invert(second)
    # 3*projector-1 has values -1 and 2 on the two full records.
    base = (third*fourth*polynomial(central).invert(modulus)*(3*projector-1)) % modulus
    cubics = [(base*polynomial(f)) % modulus for f in (x, 1)]
    # Read B1 and B0 from degrees three and zero. The two remaining
    # coefficients then determine A1 and A0 by (59).
    B = Matrix([[v.nth(3) for v in cubics], [v.nth(0)/u for v in cubics]])
    A = Matrix([[v.nth(0)/u-(1+u)*v.nth(3)-v.nth(2) for v in cubics],
                [u*v.nth(3)-(1+u)*v.nth(0)/u-v.nth(1) for v in cubics]])/d
    scale = (t+3)**4*(t*t-3)*(4*t*t-3)/((t-3)**3*(t*t+15)**4)
    K = (scale*B*A.adjugate()).applyfunc(cancel)
    assert max(Poly(entry, t, domain=ZZ).degree() for entry in K) == 8
    assert expand(K.det()-36*(t-3)**2*(t+3)**4*phi(t)*phi(-t)) == 0
    print("Chinese remainder interpolation and determinant (60) verified.")
    return K


def elimination(t, x, K, k, central, d):
    """Compute all coefficients together in Z[t,h,x] using (58) and (61)."""
    h = symbols("h")
    polynomials, _, H, X = ring("t,h,x", ZZ)
    domain = ZZ.poly_ring(t, h, x)
    first, second = map(polynomials.from_expr, Matrix([[x,1]])*K)
    scaled_C = polynomials.from_expr(cancel(k*central))
    scaled_d = polynomials.from_expr(cancel(k*d))
    k_squared = polynomials.from_expr(k)**2
    left, right = scaled_C+2*scaled_d*(X-1), -2*scaled_d*X
    rows = []
    for i in range(4):
        value = left*first**(3-i)*second**i + H*right*X**(3-i)
        for power in (5, 4):
            value = k_squared*value - value.coeff_wrt(X, power)*X**(power-4)*scaled_C**2
        assert value.degree(X) < 4
        rows.append([value.coeff_wrt(X, j) for j in range(4)])

    matrix = DomainMatrix.from_list(rows, domain)
    triples = list(combinations(range(4), 3))
    coefficients = []
    for row, col in islice(product(triples, repeat=2), 5):
        minor = matrix.extract(row, col).det()
        assert minor.degree(H) <= 3
        coefficients.append([minor.coeff_wrt(H, j) for j in range(4)])

    def final_det(last):
        values = coefficients[:3]+[coefficients[last]]
        return Poly(DomainMatrix.from_list(values, domain).det().as_expr(), t, domain=ZZ)

    first_det, second_det = final_det(3), final_det(4)
    gcd = first_det.gcd(second_det)
    assert (first_det.degree(), second_det.degree(), gcd.degree()) == (310, 311, 245)
    factors = (t-3)**54*(t+3)**79*(t*t+15)**40*phi(t)**4*phi(-t)**4
    assert gcd == Poly(126806761930752*factors, t, domain=ZZ)
    print("Degrees 310, 311 and gcd of degree 245 with all factors verified.")


def main():
    t, x = symbols("t x")
    k = (t-3)*(t*t+15)
    u, d = (t*t-9)/(t*t+15), -(t+3)**3/k
    central = x**2-(u+d)*x+d
    # Candidates for D_i in the chart y=1. They are checked before use.
    records = [
        k*x**2 - 2*(t+3)*(t*t+9)*x + (t+3)**3,
        k*x**2 - 2*(t**3-t*t-9*t-15)*x + (t-3)*(t+1)*(t+3),
        k*(t+1)*x**2 - 2*(t+3)*(t**3-t*t-15*t-45)*x + (t-3)*(t+3)**3,
        k*x**2 - 2*t*t*(t-1)*x + (t+3)*(t*t-2*t+3),
    ]
    verify_kernels(records, u, d, x)
    K = recover_matrix(t, x, u, d, central, records)
    elimination(t, x, K, k, central, d)


if __name__ == "__main__":
    main()
