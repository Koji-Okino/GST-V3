"""GST v3.76. Exact tests of two sextic residues in a degree-preserving chart.

The scalar tests are necessary conditions. A recovered quartic pair still
requires the global checks. All examples here are local or synthetic.
"""
import resource
from math import isqrt

soft, hard = resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS,
                   (min(n for n in (soft, hard, 27_500_000_000) if n >= 0), hard))

from sympy import Expr, Float, Matrix, Poly, QQ, Rational, ZZ, eye, symbols, zeros

x = symbols("x")


def pol(f):
    """Accept exact rational expressions in x, or rational/integer Poly objects."""
    if isinstance(f, Poly):
        if f.gens != (x,) or f.domain not in (QQ, ZZ):
            raise ValueError("expected a polynomial in x over Q")
    elif not isinstance(f, (int, Expr)) or (isinstance(f, Expr) and f.has(Float)):
        raise ValueError("expected exact rational coefficients")
    return Poly(f, x, domain=QQ)


def crt_pair(e, f, re, rf):
    """Return monic M and the unique unit residue R of degree below 12."""
    e, f, re, rf = map(pol, (e, f, re, rf))
    if e.degree() != 6 or f.degree() != 6 or e.gcd(f).degree() != 0:
        raise ValueError("two coprime sextics required")
    if re.gcd(e).degree() != 0 or rf.gcd(f).degree() != 0:
        raise ValueError("each residue must be a unit")
    M = (e*f).monic()
    R = (re + e*((rf-re)*e.invert(f)).rem(f)).rem(M)
    return M, R


def _data(M, R):
    M, R = pol(M), pol(R)
    if M.degree() != 12 or M.LC() != 1 or M.gcd(R).degree() != 0:
        raise ValueError("a monic degree-12 modulus and a unit residue required")
    return M, R.rem(M)


def hankel(M, R):
    """H[r,j] = [x^11] rem_M(x^(r+j) R^2), for r=0,...,6 and j=0,...,4."""
    M, R = _data(M, R)
    term = (R**2).rem(M)
    moments = []
    for _ in range(11):
        moments.append(term.nth(11))
        term = (term*pol(x)).rem(M)
    return Matrix(7, 5, lambda r, j: moments[r+j])


def det4(M, R):
    """Leading four-by-four Hankel determinant for the indicated orientation."""
    return hankel(M, R)[:4, :4].det()


def rational_square(d):
    """Test an exact rational, including zero."""
    if not isinstance(d, (int, Rational)):
        raise ValueError("exact rational required")
    p, q = map(int, Rational(d).as_numer_denom())
    return p >= 0 and isqrt(p)**2 == p and isqrt(q)**2 == q


def recover(M, R):
    """Recover a necessary quartic pair (U,V) with V = R^2 U modulo M.

    The nonvanishing orientation is normalized to a monic denominator.
    Return None on failure. Success does not certify the unsquared signs.
    """
    M, R = _data(M, R)
    for reverse, T in ((False, R), (True, R.invert(M))):
        H = hankel(M, T)
        A = H[:4, :4]
        d = A.det()
        if not d:
            continue
        if not rational_square(d):
            return None
        c = (-A.inv()*H[:4, 4]).col_join(Matrix([1]))
        if H*c != zeros(7, 1):
            return None
        u = pol(sum(c[j]*x**j for j in range(5)))
        v = (u*T**2).rem(M)
        if v.degree() > 4 or u.gcd(v).degree() != 0 or u.gcd(M).degree() != 0:
            return None
        return (v, u) if reverse else (u, v)
    return None


def _column(a, n):
    return Matrix([a.nth(j) for j in range(n)])


def _check_pair(e, f, a, b):
    """One ordered denominator/numerator pair of homogeneous quadratics."""
    assert max(a.degree(), b.degree()) == 2 and a.gcd(b).degree() == 0
    re, rf = (b*a.invert(e)).rem(e), (b*a.invert(f)).rem(f)
    M, R = crt_pair(e, f, re, rf)
    assert (R-re).rem(e).is_zero and (R-rf).rem(f).is_zero
    H = hankel(M, R)
    # Independent direct coefficient matrix of the seven high coefficients.
    terms = [(pol(x**j)*R**2).rem(M) for j in range(5)]
    C = Matrix(7, 5, lambda i, j: terms[j].nth(5+i))
    kernel = _column(a**2, 5)
    assert C.rank() == H.rank() == 4
    assert H*kernel == C*kernel == zeros(7, 1)
    A = H[:4, :4]
    d = det4(M, R)
    assert d == C[3:7, :4].det()  # reversing four coefficient rows has sign +1
    assert rational_square(d) and (d != 0) == (a.degree() == 2)
    if d:
        # Basis 1,x,a,xa. The last two vectors span a totally isotropic plane.
        L = Matrix.hstack(*(_column(g, 4) for g in (pol(1), pol(x), a, a*pol(x))))
        G = L.T*A*L
        assert L.det() == a.LC()**2 and G[2:, 2:] == zeros(2)
        assert d == (G[:2, 2:].det()/L.det())**2 and d > 0
    pair = recover(M, R)
    scale = (a.LC() if d else b.LC())**2
    assert pair == (pol(a**2/scale), pol(b**2/scale))
    return int(bool(d))


def _tests():
    if not __debug__:
        raise RuntimeError("Run without -O")
    moduli = [(x**6-1, x**6+1), ((x-3)**6, (x+2)**6),
              ((x**2+7)**3, (x-5)**4*(x+6)**2),
              (3*(x**2+5)*(x**2-2)**2, -2*(x+7)**6)]
    pairs = [(x**2, 1), (x**2+2, x+4),
             (2*x**2+x+3, 3*x**2-x+5), ((x+3)**2, (x-4)**2),
             (x**2/3+2*x-Rational(7, 5), x**2/5+Rational(1, 3))]
    count = repeated = positive = 0
    for e, f in moduli:
        e, f = pol(e), pol(f)
        for a, b in pairs:
            for u, v in ((a, b), (b, a)):
                positive += _check_pair(e, f, pol(u), pol(v))
                count += 1
                repeated += int((e*f).gcd((e*f).diff()).degree() > 0)
    assert (count, repeated, positive) == (40, 30, 32)
    print(f"Two-modulus tests: {count} ordered pairs, {repeated} with repeated roots.")
    print(f"Rank 4 and recovery: {count}. Positive squares: {positive}. "
          f"Degree drops: {count-positive}.")

    e, f = pol(x**6-1), pol(x**6+1)
    M, R = crt_pair(e, f, x**10, x**10)
    _, S = crt_pair(e, f, x**10, -x**10)
    assert (M, R, S) == (pol(x**12-1), pol(x**10), pol(x**4))
    assert (R**2).rem(M) == (S**2).rem(M) == pol(x**8)
    H = hankel(M, R)
    assert H == hankel(M, S) and H[:4, :4] == eye(4)[:, ::-1]
    assert H.rank() == 4 and det4(M, R) == 1
    assert recover(M, R) == recover(M, S) == (pol(x**4), pol(1))
    # Any quadratic numerator v and denominator u must satisfy v=T*u mod M.
    def unsquared(T):
        cols = [(T*pol(x**j)).rem(M) for j in range(3)]
        return Matrix(9, 3, lambda i, j: cols[j].nth(i+3))
    assert unsquared(R).rank() == 2 and unsquared(S).rank() == 3
    print("Sign ambiguity: identical squared data, unsquared ranks 2 and 3.")

    for T, rank, d in [(x**11, 2, 0), (x**3, 5, 0), (x**4+2*x, 5, 1),
                        (x**5+x**2+1, 5, -4), (x**9+x**5+x+1, 4, 65)]:
        assert hankel(M, T).rank() == rank and det4(M, T) == d
        assert recover(M, T) is None
    assert rational_square(Rational(16, 49)) and not rational_square(Rational(4, 7))
    print("Five rejection controls passed, including rank 4 with determinant 65.")
    print("Synthetic residues only. No global sextic example is asserted.")


if __name__ == "__main__":
    _tests()
