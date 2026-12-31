"""Exact binary-form examples over QQ, with all root multiplicities retained."""
from rebuild import ROOT  # apply the common address-space limit
from functools import reduce
from itertools import combinations
from math import prod

from sympy import Poly, QQ, symbols

if not __debug__:
    raise RuntimeError("Run without -O")

x, y = symbols("x y")
I = tuple(range(5))
PAIRS = tuple(combinations(I, 2))
TRIPLES = tuple(combinations(I, 3))


def poly(f):
    return Poly(f, x, y, domain=QQ)


ONE = poly(1)


def gcd(items):
    return reduce(lambda f, g: f.gcd(g), items).monic()


def triple(f, indices):
    return prod(f[i]-f[j] for i, j in combinations(indices, 2))


def even(u, v):
    return (0, u*(u-v), v*(u+v), u*(u+v), v*(v-u))


def symbolic():
    # x and y play the roles of independent indeterminates U and V.
    f = tuple(map(poly, even(x, y)))
    h = poly(x*y*(x**2-y**2))
    products = {t: triple(f, t) for t in TRIPLES}
    assert products[0, 1, 3] == poly(-2*x**2)*h
    assert products[0, 2, 4] == poly(-2*y**2)*h
    assert gcd((products[0, 1, 3], products[0, 2, 4])) == h
    for p in products.values():
        p.exquo(h)
    print("Symbolic even family: ten divisibilities and both signed triple identities passed.")


def determinants(f, edges):
    # Expand the determinant of rows 1, F, F^2, F^3, dF along the last row.
    # Each 4-column Vandermonde minor has six differences, so reversing
    # their signs does not change the minor.
    minors = [(-1)**j * prod(edges[e] for e in PAIRS if j not in e) for j in I]
    return tuple(sum(minors[j]*f[j].diff(z) for j in I) for z in (x, y))


def check(n, entries, expected_d, expected_b):
    f = tuple(map(poly, entries))
    assert len(f) == 5 and f[0].is_zero and gcd(f) == ONE
    assert all(g.is_homogeneous and g.total_degree() == n for g in f[1:])
    edges = {(i, j): f[i]-f[j] for i, j in PAIRS}
    assert all(not p.is_zero for p in edges.values())
    v = gcd(triple(f, t) for t in TRIPLES)

    # Use homogeneous gcds throughout. In the chart y=1, the factor y
    # represents a root at infinity and must be counted as well.
    def split(s):
        within = [g for (i, j), g in edges.items() if (i in s) == (j in s)]
        return gcd([v] + within)

    singles = [split((i,)) for i in I]
    pairs = [split(e) for e in PAIRS]
    assert all(a.gcd(b) == ONE for a, b in combinations(singles+pairs, 2))
    D, B = prod(singles), prod(pairs)
    assert D == poly(expected_d).monic() and B == poly(expected_b).monic()
    assert D*B == v
    d, e = D.total_degree(), B.total_degree()
    assert 61*v.total_degree() < 142*n

    # Compute the residual factor separately on each of the ten edges.
    residual = []
    for (i, j), g in edges.items():
        forced = prod(a for k, a in enumerate(singles) if k not in (i, j))
        forced *= prod(b for s, b in zip(PAIRS, pairs) if (i in s) == (j in s))
        residual.append(g.exquo(forced))
    R = prod(residual)
    assert prod(edges.values()) == D**6 * B**4 * R
    assert R.total_degree() == 10*n - 6*d - 4*e

    # z_i is five times the centered value.
    total = sum(f)
    z = [5*g-total for g in f]
    p2, p4 = (sum(g**k for g in z) for k in (2, 4))
    phi = (30*p4 - 7*p2**2).mul_ground(QQ(1, 8*5**4))
    assert not phi.is_zero and phi.exquo(B**2).total_degree() == 4*n-2*e

    dx, dy = determinants(f, edges)
    assert (poly(x)*dx + poly(y)*dy).is_zero
    # Test both affine charts and the homogeneous determinant after
    # removal of the chart factor, including when y divides D or B.
    det = dx.exquo(poly(y))
    assert det == -dy.exquo(poly(x))
    for g in (dx, dy, det):
        g.exquo(D**4 * B**3)
    if not det.is_zero:
        assert det.total_degree() == 7*n-2
    return R, det


def main():
    symbolic()
    tests = []
    tests.append(check(1, (0, x, 2*x, 3*x, y), x, 1))
    for n in range(2, 11):
        a, b = n//2, n-n//2
        w = x**a * y**b
        for c, h in ((1, 4), (0, 0)):
            f = (0, x**n+y**n+c*w, y**n+h*w, 2*w, 3*w)
            R, det = check(n, f, y**b, x**a)
            if c == 0:
                R.exquo(poly(x**b*y**a))
            else:
                assert R.gcd(poly(x*y)) == ONE
            tests.append((R, det))
    print("Degrees 1 to 10: 19 cases, including mixed splits and excess at split roots.")
    for k in range(1, 6):
        u, v = x**k, y**k
        tests.append(check(2*k, even(u, v), 1, u*v*(u**2-v**2)))
    print("Even degrees 2 to 10: five exact gcds of degree 2n, with an infinity root of order n/2.")
    for k in range(1, 4):
        # A common scaling of four Riccati solutions gives zero determinant.
        nodes = range(1, 5)
        factors = {i: y**k+i*x**k for i in nodes}
        f = (0,) + tuple(i*prod(factors[j] for j in nodes if j != i) for i in nodes)
        R, det = check(3*k, f, y**k*prod(factors.values()), 1)
        assert det.is_zero and R.total_degree() == 0
        tests.append((R, det))
    print("Degrees 3, 6 and 9: three zero determinants with constant residual factor.")
    assert len(tests) == 27 and any(not det.is_zero for _, det in tests)
    print("All 27 families passed the split, residual, quartic, determinant and degree checks.")


def larger_examples():
    """Compute finite and infinite orders independently on the chart Y = 1."""
    # All five entries are homogenized to n, each triple product to 3*n.
    # The largest affine degree gives the smallest order at infinity.
    def check_chart(n, entries, expected, infinity):
        f = tuple(Poly(g, x, domain=QQ) for g in entries)
        unit = Poly(1, x, domain=QQ)
        assert len(f) == 5 and f[0].is_zero and gcd(f) == unit
        assert max(g.degree() for g in f) == n
        values = [triple(f, t) for t in TRIPLES]
        assert len(values) == 10 and all(not v.is_zero for v in values)
        finite = gcd(values)
        order = 3*n - max(v.degree() for v in values)
        assert finite == Poly(expected, x, domain=QQ).monic() and order == infinity
        degree = finite.degree() + order
        bound = (142*n-1)//61
        assert degree <= bound < (7*n-1)//3
        print(f"n={n}: finite gcd degree {finite.degree()}, infinity order {order}, "
              f"v={degree}, integer bound {bound}.")

    # Mixed splits with excess, followed by (42) and the zero-determinant family.
    check_chart(61, (0, x**61 + 1, 1, 2*x**30, 3*x**30), x**30, 31)
    t = x**61
    check_chart(122, even(t, 1), t*(t**2-1), 61)
    nodes = range(1, 5)
    factors = {i: 1 + i*t for i in nodes}
    family = (0,) + tuple(i*prod(factors[j] for j in nodes if j != i) for i in nodes)
    check_chart(183, family, prod(factors.values()), 61)


if __name__ == "__main__":
    main()
    larger_examples()
