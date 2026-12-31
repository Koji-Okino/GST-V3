"""GST v3.78. Symbolic and local residue checks in characteristic zero.

The local tests recover the cubic coefficients from four nodes. The fifth
value enters the symmetric sums. Its derivative need not be predicted by
that cubic. These tests check local leading terms, not five-node solutions
or realizations by global forms. Orders of w are prescribed in the models.
"""
from itertools import combinations
import resource

soft, hard = resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS,
                   (min(n for n in (soft, hard, 27_500_000_000) if n >= 0), hard))
if not __debug__:
    raise RuntimeError("Run without -O")

from sympy import QQ, cancel, field, symbols

K, t = field("t", QQ)
C, I, J, K1, L = labels = tuple(range(5))
pairs = tuple(combinations(labels, 2))


def leaf_pairs(f):
    return sum(i*j for i, j in combinations(f[1:], 2))


def moment(f):
    # The coefficient multiplying the leading cubic coefficient a in R.
    c, *outside = f
    total = sum(outside)
    products = leaf_pairs(f)
    return c*c+c*total/4+products/6


def symbolic():
    c, i, j, k, a, b, h, d = symbols("c i j k a b h d")

    def cubic(x):
        return a*x**3+b*x**2+h*x+d

    def slope(x, y):
        return cancel((cubic(x)-cubic(y))/(x-y))

    A = (slope(i, j)+slope(c, k)-slope(i, k)-slope(c, j))/((i-c)*(j-k))
    B = (slope(c, i)-slope(i, j))/(c-j)-A*(c+i+j)
    assert cancel(A-a) == cancel(B-b) == 0

    linear = slope(i, j)-A*(i**2+i*j+j**2)-B*(i+j)
    assert cancel(linear-h) == 0
    f = (c, i, j, k, symbols("l"))
    Jvalue = (a*leaf_pairs(f)-2*h)/4
    Rvalue = a*moment(f)+b*c
    # This identity uses all five nodes of a common cubic.
    star = sum(slope(c, x) for x in f[1:])
    leaves = sum(slope(x, y) for x, y in combinations(f[1:], 2))
    assert cancel(Rvalue-star/4+leaves/12-Jvalue) == 0

    s, u, v, r, m = symbols("s u v r m")
    # At a finite two-class specialization the logarithmic slopes have
    # residue r within either class and zero across classes.
    ra = 2*r/(u-v)**2
    rb = -r/(v-u)-ra*(v+2*u)
    assert cancel(rb+3*r*(u+v)/(u-v)**2) == 0
    assert cancel(ra*moment((v, u, u, v, v))+rb*v-r/3) == 0
    assert cancel(ra.subs({u: s, v: -s, r: 1})-1/(2*s**2)) == 0
    assert cancel(rb.subs({u: s, v: -s, r: 1})) == 0
    assert cancel(moment((s, -s, s, -s, -s))/(2*s**2)-QQ(1, 4)) == 0
    rc = r-3*ra*u**2-2*rb*u
    assert cancel(ra*leaf_pairs((v, u, u, v, v))-2*rc) == 0
    rc_d = rc.subs({u: s, v: -s, r: 1})
    assert cancel((leaf_pairs((s, -s, s, -s, -s))/(2*s**2)-2*rc_d)/4-QQ(1, 4)) == 0
    # For a pole on the triple, scale every node by t^m. The finite
    # slopes of the scaled system acquire a common m/t shift, removed
    # when converting the residue of R back to the original scale.
    assert cancel((ra*moment((v, u, u, v, v))+rb*v).subs(u, 0)-m
                  - (r/3-m)) == 0


def first(poly):
    return min(mon[0] for mon in poly)


def order(x):
    return first(x.numer)-first(x.denom) if x else float("inf")


def residue(x):
    # Exact Laurent coefficient from the initial terms, after checking
    # that all terms of order below -1 have cancelled.
    n = order(x)
    assert n >= -1
    if n != -1:
        return QQ.zero
    return x.numer[(first(x.numer),)]/x.denom[(first(x.denom),)]


def model(f, weights, edge, r, expected, *, finite=False):
    w = [t**power for power in weights]
    slopes = {}
    for i, j in pairs:
        delta = f[i]-f[j]
        minor = -w[i]*w[j]*delta
        same = (i in edge) == (j in edge)
        assert order(minor) == (r if same else 0)
        log_deriv = delta.diff(t)/delta
        assert residue(log_deriv) == order(delta)
        slopes[i, j] = slopes[j, i] = log_deriv
    c, i, j, k, _ = f
    a = (slopes[I, J]+slopes[C, K1]-slopes[I, K1]-slopes[C, J])/((i-c)*(j-k))
    b = (slopes[C, I]-slopes[I, J])/(c-j)-a*(c+i+j)
    if finite:
        # The first and second nodes are in different classes.
        u, v = i.numer[(0,)]/i.denom[(0,)], c.numer[(0,)]/c.denom[(0,)]
        assert residue(a) == 2*r/(u-v)**2
        assert residue(b) == -3*r*(u+v)/(u-v)**2
    value = a*moment(f)+b*c
    assert residue(value) == expected
    linear = slopes[I, J]-a*(i*i+i*j+j*j)-b*(i+j)
    assert linear == slopes[C, K1]-a*(c*c+c*k+k*k)-b*(c+k)
    simple = (a*leaf_pairs(f)-2*linear)/4
    assert residue(simple) == (QQ(1, 4) if C in edge else 0)


def weighted_model(f, powers, edge, r, expected):
    """Use x=w/G as denominator. Fit two nodes from each class.

    A pole of order p corresponds to ord(x)=p. At a retained omitted
    root the other class must vanish to the required order as well.
    """
    outside = [n for n in labels if n not in edge]
    i, j = edge
    k, l, _ = outside
    m = powers[k]
    g = r-1-m
    assert min(powers) == 0 and g >= 0
    x = [t**power for power in powers]
    G = t**g
    assert all(order(G*x[n]) == r-1 for n in outside)
    assert all(order(f[n]) == -powers[n] if powers[n] else order(f[n]) >= 0
               for n in labels)
    if C in edge:
        if m:
            assert m == r-1 and all(order(f[n]) >= m for n in edge)
        else:
            assert min(powers[i], powers[j]) == r
            assert all(order(f[n]) >= r for n in outside)

    slopes = {}
    for u, v in pairs:
        diff = f[v]-f[u]
        same = (u in edge) == (v in edge)
        assert order(x[u]*x[v]*diff) == (r if same else 0)
        slope = diff.diff(t)/diff
        assert residue(slope) == order(diff)
        slopes[u, v] = slopes[v, u] = slope

    a = ((slopes[i, j]+slopes[k, l]-slopes[i, l]-slopes[k, j])
         / ((f[i]-f[k])*(f[j]-f[l])))
    b = (slopes[i, j]-slopes[j, k])/(f[i]-f[k])-a*(f[i]+f[j]+f[k])
    assert order(a) == sum(powers)+g-r
    # Choose two finite nodes for the linear coefficient.
    u, v = (k, l) if powers[i] else (i, j)
    linear = slopes[u, v]-a*(f[u]**2+f[u]*f[v]+f[v]**2)-b*(f[u]+f[v])
    simple = (a*leaf_pairs(f)-2*linear)/4
    assert residue(simple) == expected


def weighted():
    counts = [0]*5
    tested, omitted = (I, J), (C, J)
    for r in range(1, 7):
        h = t**r
        # No poles, including repeated roots after extracting G.
        f = (5+h, 2+h, 2+3*h, 5+4*h, 5+5*h)
        weighted_model(f, (0,)*5, tested, r, 0)
        counts[0] += 1
        orders = [(p, p) for p in range(1, r+1)]+[(r, r+1), (r+1, r)]
        for p, q in orders:
            # Equal pole orders below r require identical leading terms.
            z = (2+3*t**(r-p))/t**p if p == q else 3/t**q
            f = (5+h, 2/t**p, z, 5+4*h, 5+5*h)
            weighted_model(f, (0, p, q, 0, 0), tested, r, 0)
            counts[1] += 1
        for m in range(1, r):
            triple = [(5+n*t**(r-m))/t**m for n in (1, 4, 5)]
            f = (triple[0], 2+h, 2+3*h, triple[1], triple[2])
            weighted_model(f, (m, 0, 0, m, m), tested, r, 0)
            counts[2] += 1
        for p, q in ((r, r), (r, r+1), (r+1, r)):
            f = (2/t**p, h, 3/t**q, 4*h, 5*h)
            weighted_model(f, (p, 0, q, 0, 0), omitted, r, -QQ(r, 2))
            counts[3] += 1
        if r >= 2:
            m = r-1
            f = (2*t**m, (5+t)/t**m, 2*t**m+3*h, (5+4*t)/t**m, (5+5*t)/t**m)
            weighted_model(f, (0, m, 0, m, m), omitted, r, r)
            counts[4] += 1
    assert counts == [6, 33, 15, 18, 5]
    print("Weighted cases with x=w/G, multiplicities 1 to 6:")
    print(f"Tested: {counts[0]} finite, {counts[1]} pair poles, {counts[2]} triple poles.")
    print(f"Omitted: {counts[3]} normal, {counts[4]} reversed.")
    print(f"Additional J residues: {sum(counts)}. Additional pair checks: {10*sum(counts)}.")


def run():
    symbolic()
    ordinary_d = ordinary_t = poles_pair = poles_triple = off = 0
    for sign in (1, -1):
        s = 3*sign
        # D: c and j form the pair. The other three have opposite value.
        f = (s+t, -s+2*t, s+3*t, -s+4*t, -s+5*t)
        model(f, (0,)*5, (C, J), 1, QQ(1, 4), finite=True)
        ordinary_d += 1
        u, v = 2*sign, 5*sign
        # T: i and j form the pair. The triple has value v.
        f = (v+t, u+2*t, u+3*t, v+4*t, v+5*t)
        model(f, (0,)*5, (I, J), 1, QQ(1, 3), finite=True)
        ordinary_t += 1

    # At a simple T root with poles on the pair, min(p,q)=1.
    for p in range(1, 11):
        for q in range(1, 11):
            if min(p, q) != 1:
                continue
            f = (5+t, 2/t**p+1, 3/t**q-1, 5+4*t, 5+5*t)
            model(f, (0, p, q, 0, 0), (I, J), 1, QQ(1, 3))
            poles_pair += 1
    # At a repeated T root the outside orders equal r-1. The poles
    # coincide to relative order one, also when r=2.
    for r in range(2, 7):
        m = r-1
        f = ((5+t)/t**m, 2+t, 2+t+3*t**r, (5+4*t)/t**m, (5+5*t)/t**m)
        model(f, (m, 0, 0, m, m), (I, J), r, QQ(r, 3)-m)
        poles_triple += 1
    # Off B one pole is possible. To stress cancellation in R use
    # unrelated finite values with different first derivatives.
    for m in range(1, 11):
        f = (3/t**m+1, 1+t, 2+4*t, 3+9*t, 4+16*t)
        model(f, (m, 0, 0, 0, 0), (), 0, -m)
        off += 1
        g = (f[1], f[0], *f[2:])
        model(g, (0, m, 0, 0, 0), (), 0, 0)
        off += 1
    counts = ordinary_d, ordinary_t, poles_pair, poles_triple, off
    assert counts == (2, 2, 19, 5, 20)
    print("Symbolic cubic slopes and two-class residue identities verified.")
    print(f"Finite nodes: {ordinary_d} D roots and {ordinary_t} tested roots.")
    print(f"Simple tested roots with two poles: {poles_pair} (orders 1 to 10, minimum 1).")
    print(f"Repeated tested roots with three poles: {poles_triple} (multiplicities 2 to 6).")
    print(f"Off B: {off} models (pole at c or at i, orders 1 to 10).")
    print(f"Residues of J and R: {sum(counts)} each. Minor orders and logarithmic slopes: {10*sum(counts)} pairs.")
    weighted()
    print("Four-node interpolation only. No global five-node solution is asserted.")


if __name__ == "__main__":
    run()
