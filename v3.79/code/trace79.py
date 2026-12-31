"""GST v3.79. Exact local residues, polynomial shifts and signed sums.

Python 3.10+, SymPy, Linux or WSL. The variable t is a local parameter.
The local models prescribe the minor orders and fit derivatives at four
nodes. The fifth node enters the symmetric sums. Its derivative need not
lie on that cubic. These models do not construct global sextics.
"""
import resource
from fractions import Fraction
from itertools import combinations

soft, hard = resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS,
                   (min(n for n in (soft, hard, 27_500_000_000) if n >= 0), hard))
if not __debug__:
    raise RuntimeError("Run without -O")

from sympy import Poly, QQ, cancel, field, symbols

K, t = field("t", QQ)
I = tuple(range(5))
EDGES = tuple(combinations(I, 2))
PAIR = (0, 1)


def products(nodes, center):
    """Sum of the six products formed without the indicated label."""
    return sum(nodes[i]*nodes[j] for i, j in EDGES if center not in (i, j))


def symbolic():
    u, v, r = symbols("u v r")
    theta = (u+v)/(u-v)
    # The residues of the logarithmic slopes are r within either
    # class and zero across classes. Recover the cubic coefficients.
    ra = 2*r/(u-v)**2
    rb = r/(u-v)-ra*(2*u+v)
    linear = r-3*ra*u**2-2*rb*u
    assert cancel(rb+3*r*(u+v)/(u-v)**2) == 0
    assert cancel(linear-r*(3*theta**2-1)/2) == 0
    for center in I:
        val = (ra*products((u, u, v, v, v), center)-2*linear)/4
        target = r*(1-3*theta)/4 if center in PAIR else 0
        assert cancel(val-target) == 0
        assert cancel(val.subs(v, -u)-(r/4 if center in PAIR else 0)) == 0


def first(poly):
    return min(index[0] for index in poly)


def order(x):
    return first(x.numer)-first(x.denom) if x else float("inf")


def residue(x):
    """Extract the coefficient of 1/t and rule out all higher poles."""
    n = order(x)
    assert n >= -1
    if n == -1:
        return x.numer[(first(x.numer),)]/x.denom[(first(x.denom),)]
    return QQ.zero


def local(nodes, poles, r, theta):
    """Check one model with the pair in positions 0,1 and the triple in 2,3,4."""
    denom = [t**m for m in poles]
    g = r-1-poles[2]   # local order of the common Wronskian divisor
    assert g >= 0 and all(m+g == r-1 for m in poles[2:])
    for j, m in enumerate(poles):
        assert order(nodes[j]) == -m if m else order(nodes[j]) >= 0
    slope = {}
    for i, j in EDGES:
        diff = nodes[i]-nodes[j]
        same = (i in PAIR) == (j in PAIR)
        assert order(denom[i]*denom[j]*diff) == (r if same else 0)
        slope[i, j] = diff.diff(t)/diff
        assert residue(slope[i, j]) == order(diff)
    # Determine the cubic by the data at 0,1,2,3 via divided differences.
    i, j, k, l, _ = nodes
    a = ((slope[0, 1]+slope[2, 3]-slope[0, 3]-slope[1, 2])
         / ((i-k)*(j-l)))
    b = (slope[0, 1]-slope[1, 2])/(i-k)-a*(i+j+k)
    assert order(a) == sum(poles)+g-r
    # Use two finite nodes for the linear coefficient.
    p, q = (2, 3) if poles[0] else PAIR
    x, y = nodes[p], nodes[q]
    linear = slope[p, q]-a*(x*x+x*y+y*y)-b*(x+y)
    assert residue(linear) == QQ(r, 2)*(3*theta**2-1)
    for center in I:
        value = (a*products(nodes, center)-2*linear)/4
        target = QQ(r, 4)*(1-3*theta) if center in PAIR else QQ.zero
        assert residue(value) == target


def models():
    finite = pair = triple = 0
    for r in range(1, 7):
        h = t**r
        for u, v in ((2, 5), (3, -3), (0, 7), (5, 0)):
            nodes = (u+h, u+3*h, v+2*h, v+4*h, v+5*h)
            local(nodes, (0,)*5, r, QQ(u+v, u-v))
            finite += 1
        # For equal pole orders p below r, the leading terms must
        # agree. For unequal orders the smaller order must be r.
        orders = [(p, p) for p in range(1, r+1)]
        for j in range(r+1, 11):
            orders.extend(((r, j), (j, r)))
        for p, q in orders:
            z = (2+3*t**(r-p))/t**p if p == q else 3/t**q
            nodes = (2/t**p, z, 5+h, 5+4*h, 5+5*h)
            local(nodes, (p, q, 0, 0, 0), r, QQ.one)
            pair += 1
        for m in range(1, r):
            outside = tuple((5+j*t**(r-m))/t**m for j in (1, 4, 5))
            local((2+h, 2+3*h, *outside), (0, 0, m, m, m), r, -QQ.one)
            triple += 1
    assert (finite, pair, triple) == (24, 99, 15)
    total = finite+pair+triple
    print(f"Local models: {finite} finite, {pair} pair poles, {triple} triple poles.")
    print(f"Minor and slope checks: {10*total}. Linear residues: {total}.")
    print(f"J residues over all five centers: {5*total}.")


def shifts():
    """Interpolate a common shift, including nonreal conjugate points."""
    x = symbols("x")
    moduli = [Poly(f, x, domain=QQ) for f in
              (x-1, x-2, x-3, x-4, x*x+1, x*x+2)]
    one = Poly(1, x, domain=QQ)
    counts = [0]*5
    for n in range(5):
        for selected in combinations(moduli, n):
            m = one
            for factor in selected:
                m *= factor
            d = m.degree()
            if d > 4:
                continue
            counts[d] += 1
            shift = one*0
            data = []
            for j, factor in enumerate(selected, 1):
                u, v = one*(j+1)+x, one*(2*j+6)+x
                assert (u-v).gcd(factor) == one
                target = -(u+v).mul_ground(QQ(1, 2))
                q = m.exquo(factor)
                shift += target*q*q.invert(factor)
                data.append((factor, u, v))
            shift = shift.rem(m)
            assert shift.degree() < d
            for factor, u, v in data:
                assert (u+v+2*shift).rem(factor).is_zero
                assert (u+shift).gcd(factor) == one
                assert (v+shift).gcd(factor) == one
    assert counts == [1, 4, 8, 12, 14]
    print("Shift tests by number of points (0 to 4):", *counts)


def signed_sums():
    """Pure incidence arithmetic with the two parts of a K(2,3)."""
    for pair in EDGES:
        sign = [(-1 if i in pair else 1) for i in I]
        triangle = tuple(e for e in EDGES if all(i not in pair for i in e))
        cross = tuple(e for e in EDGES if len(set(e) & set(pair)) == 1)
        assert len(triangle) == 3 and len(cross) == 6 and sum(sign) == 1
        assert all(sign[i]+sign[j] == 0 for i, j in cross)
        # Test the linear identity on every coordinate vector.
        for edge in EDGES:
            left = sum(sign[i] for i in edge)
            right = 2*(int(edge in triangle)-int(edge == pair))
            assert left == right
        # Each vertex meets degree 24. The coefficient at infinity
        # is -delta/2, so each incident theta sum is (24+2*delta)/3.
        for g, expected in ((0, Fraction(16, 3)), (1, Fraction(6))):
            delta = 4+2*g
            total = sum(sign)*Fraction(24+2*delta, 3)/2
            assert total == expected
        # In the g=1 case each of two triangle edges has one triple
        # root of multiplicity two and four pair degrees.
        assert 2*(4-2)+6-6 < 6
    print("K(2,3): 10 partitions, 100 signed edge checks.")
    print("Required triangle minus pair sums: 16/3 for g=0, 6 for g=1.")


if __name__ == "__main__":
    symbolic()
    print("Symbolic finite-node residues verified.")
    models()
    shifts()
    signed_sums()
    print("Local four-node interpolation and arithmetic only. No global example.")
