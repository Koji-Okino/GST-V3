"""Exact checks for the propagation of leading coefficients.

Recover the first coefficients from the collision equations and apply
the position changes to the truncated series over Q(p,D,a,K). Also
check the scalar identity symbolically. In finite examples reconstruct
normalized polynomials from the two collision equations and evaluate the
position changes in all coordinates, keeping the common translation.
For selected examples also verify membership in the actual long image
by rational row reduction on products of centered moments.
"""
from collections import Counter
from functools import cache
from itertools import product
from math import comb, gcd
from pathlib import Path
from runpy import run_path

run_path(str(Path(__file__).resolve().with_name("limit.py")))

from flint import fmpq as Q, fmpq_mat, fmpq_mpoly_ctx
from sympy import QQ
from sympy.polys.fields import field


def scalar(p, D, a, K):
    z = K-2*D
    M, b = p+D, D-a
    return ((z-1)*(2*a+z)*(2*b+z)*(M+z+1)*(2*M+z+2)
            / (2*(D+z)*(D+z+1)*(K+2)*(2*M+2*z+1)))


def recover(D, a, K):
    """Extract four equations from (40) and solve for v,u,xi,gamma."""
    # Fix exponent 2 outside slots 1 and 2. Derivatives in any of the
    # omitted slots cannot contribute, by the individual degree bound.
    # Columns are unordered exponent pairs, ending with the constant 1.
    cols = [(0, 2), (1, 2), (0, 1), (1, 1), (2, 2)]
    rows = [[0*K for _ in cols] for _ in range(4)]
    for r, s in product(range(3), repeat=2):
        if r+s == 0:
            continue
        c = cols.index(tuple(sorted((r, s))))
        k = K+4-r-s  # exponent of delta
        # Evaluate at y_1=0 (negate the equation) and at y_1=delta.
        # Keep y_2 to power 2 or 1, in that order.
        if s:
            j = 2*(2-s)
            rows[j][c] += (r == 0)*k + (r == 1)*(1+D-a)
            rows[j+1][c] += k-a*r
        if r == 0 and s == 2:  # derivative with respect to y_2
            rows[2][c] += s
    for i, row in enumerate(rows):
        pivot = row[i]
        assert pivot
        rows[i] = [x/pivot for x in row]
        for j, other in enumerate(rows):
            if j != i and other[i]:
                rows[j] = [x-other[i]*y for x, y in zip(other, rows[i])]
    v, u, xi, gamma = (-row[-1] for row in rows)
    return u, v, gamma


def direct(p, D, a, K, u, v, gamma):
    """Apply (47)-(48) through order K+2, retaining all powers of t."""
    # A key (j,q,E) records delta^(K+j) t^q and the sorted y exponents
    # different from 2. Values are coefficients per single monomial.
    # All shifts are nonnegative, so larger j never feed back.
    f = {(0, 0, ()): 1+0*K, (1, 0, (1,)): u,
         (2, 0, (0,)): v, (2, 0, (1, 1)): gamma}

    def apply(poly, i, multiply=False):
        # R_i or L_i. For each relative coordinate x expand
        # ((t+x)^(i+1)-t^(i+1)) d/dx and mass*(t+x)^i.
        out = Counter()
        for (j, q, E), c in poly.items():
            if not multiply:
                out[j, q+i, E] += q*c  # t^(i+1) d/dt
            out[j, q+i, E] += (1 if multiply else -2)*(D-a)*c
            for s in range(i+1):
                m = (1 if multiply else -2)*comb(i, s)
                d = 0 if multiply else comb(i+1, s+1)
                if j+s <= 2:
                    out[j+s, q+i-s, E] += c*(a*m+(K+j)*d)
                for e in sorted(set(E) | {2}):
                    target = list(E)
                    if e != 2:
                        target.remove(e)
                    if e+s != 2:
                        target.append(e+s)
                    # Count predecessor choices for a fixed target.
                    count = p-len(target) if e+s == 2 else target.count(e+s)
                    out[j, q+i-s, tuple(sorted(target))] += c*count*(m+e*d)
        return {key: val for key, val in out.items() if val}

    M, n = p+D, K+2*p
    lam, mu = 2*(n-M), 3*n-4*M
    first = apply(f, 1)
    result = Counter(apply(f, 2))
    for weight, terms in [(-2/lam, apply(first, 1, multiply=True)),
                          (-mu/(lam*(lam+1)), apply(first, 1))]:
        for key, val in terms.items():
            result[key] += weight*val
    assert {k: v for k, v in result.items() if v} == {(2, 0, ()): scalar(p, D, a, K)}


def symbolic():
    _, p, D, a, K = field("p,D,a,K", QQ)
    M, b = p+D, D-a
    h = K+2*p
    lam, mu = 2*(h-M), 3*h-4*M
    u = -(K-2*a)/(K-D)
    v = -(1+b)*u/(K+2)
    w = (2*v-(K+1-2*a)*u)/(K+1-D)
    recovered = recover(D, a, K)
    assert recovered == (u, v, w)
    direct(p, D, a, K, *recovered)
    print("Q(p,D,a,K): (40) recovers (46); direct (47)-(48) through order K+2 give (53)")
    # Local coefficients for L_1, L_1^2, L_2 in the indicated order.
    lead = K-2*a-p*u
    next_one = (K+1-2*a)*u-2*v-(p-1)*w
    twice = (K+1-2*a)*lead-p*next_one
    second = K-2*a-2*p*v
    assert lead == -lam*u/2
    assert next_one == -lam*w/2
    value = second-2*(a*lead+p*next_one)/lam-mu*twice/(lam*(lam+1))
    assert value == scalar(p, D, a, K)
    print("Scalar identity in Q(p,D,a,K) and two local coefficients verified")


def candidate(ctx, p, D, a, K):
    """Coefficient by number i of ones and j of zeros among y exponents."""
    b = D-a

    @cache
    def coeff(i, j):
        if not i and not j:
            return Q(1)
        if j:
            # Derivative at the slot y=0, using one of the j zeros.
            extra = 2*i*coeff(i-1, j) if i else 0
            return -((j+b)*coeff(i+1, j-1)+extra)/(K+i+2*j)
        # Subtract the equation at y=0 from the equation at y=delta.
        extra = 2*(i-1)*coeff(i-2, 1) if i > 1 else 0
        return (extra-(K+i-1-2*a)*coeff(i-1, 0))/(K+i-1-D)

    data = {}
    for row in product(range(3), repeat=p):
        i, j = row.count(1), row.count(0)
        data[row+(K+i+2*j, 0)] = coeff(i, j)
    return ctx.from_dict(data)


def collisions(f, p, a, b, stats):
    slots = f.context().gens()
    d = slots[p]
    common = f.derivative(p+1)-sum(f.derivative(i) for i in range(p+1))
    for i in range(p):
        at_zero = common-b*f.derivative(i)
        at_delta = f.derivative(p)-a*f.derivative(i)
        values = list(slots)
        values[i] = d
        assert not at_zero.subs({i: 0}) and not at_delta.compose(*values)
        stats["faces"] += 2


def partitions(n, low=2):
    if n == 0:
        yield ()
    for i in range(low, n+1):
        for rest in partitions(n-i, i):
            yield (i,) + rest


def membership(ctx, p, M, a, targets, stats):
    # All targets and generators are translation invariant. Set t=0.
    # Use all centered elementary coefficients above M times products
    # of centered moments. We test every monomial up to symmetry.
    *y, d, t = ctx.gens()
    b = M-p-a
    mean = (sum(y)+a*d)/M
    shifted = [(1, x-mean) for x in y]+[(a, d-mean), (b, -mean)]
    top = max(targets)
    moment = {i: sum(m*x**i for m, x in shifted) for i in range(2, top+1)}
    elem = [ctx.constant(1), ctx.constant(0)]
    for i in range(2, top+1):
        elem.append(-sum(moment[j]*elem[i-j] for j in range(2, i+1))/i)
    for k, f in targets.items():
        vectors = []
        for j in range(M+1, k+1):
            for part in partitions(k-j):
                g = elem[j]
                for exponent in part:
                    g = g*moment[exponent]
                vectors.append(g.to_dict())
        vectors.append(f.to_dict())
        keys = sorted({key for vector in vectors for key in vector
                       if tuple(sorted(key[:p])) == key[:p]})
        matrix = [[v.get(key, 0) for key in keys] for v in vectors]
        r = fmpq_mat(matrix[:-1]).rank()
        assert fmpq_mat(matrix).rank() == r
        stats["membership"] += 1
        stats["pivots"] += r


def check(p, M, H, values, direct, stats):
    D, a = M-p, Q(M, H)
    b = D-a
    assert gcd(M, H) == 1 and (D-1)*H-2*M > max(M, H)
    ctx = fmpq_mpoly_ctx.get(tuple('y%d' % i for i in range(p))+('delta', 't'))
    *y, d, t = ctx.gens()
    coords = [x+t for x in y]+[d+t, t]
    masses = [1]*p+[a, b]

    def moment(i):
        return sum(m*x**i for m, x in zip(masses, coords))

    def action(i, f):
        # Derivatives at fixed original positions, including the t slot.
        diffs = [f.derivative(j) for j in range(p+1)]
        diffs.append(f.derivative(p+1)-sum(diffs))
        return sum(x**(i+1)*df for x, df in zip(coords, diffs))-2*moment(i)*f

    targets = {}
    for z in values:
        K = 2*D+z
        h = K+2*p
        lam, mu = 2*(h-M), 3*h-4*M
        f = candidate(ctx, p, D, a, K)
        assert f.to_dict()[(2,)*p+(K, 0)] == 1
        collisions(f, p, a, b, stats)
        first = action(1, f)
        second = action(2, f)
        twice = action(1, first)
        result = second-2*moment(1)*first/lam-mu*twice/(lam*(lam+1))
        c = scalar(p, D, a, K)
        assert (c == 0) == (z == 1)
        target = c*candidate(ctx, p, D, a, K+2)
        assert result == target
        stats["zero" if not c else "nonzero"] += 1
        # Wrong coefficient of R_1 L_1. Include the vanishing case.
        wrong = second-moment(1)*first/lam-mu*twice/(lam*(lam+1))
        assert wrong != target
        stats["controls"] += 1
        if z in direct:
            targets[h] = f
    if targets:
        membership(ctx, p, M, a, targets, stats)
    print("p M H", p, M, H, "z", *values)


if __name__ == "__main__":
    stats = Counter()
    symbolic()
    check(3, 6, 13, range(-1, 8), (0, 1, 2, 3, 4, 5), stats)
    check(3, 7, 8, range(-2, 7), (1, 2, 3), stats)
    check(4, 8, 9, range(-2, 7), (), stats)
    check(5, 11, 8, (0, 1, 2, 3, 10, 19), (), stats)
    assert stats["zero"] == 4 and stats["nonzero"] == 29
    assert stats["controls"] == 33 and stats["membership"] == 9
    print("Collision equations", stats["faces"])
    print("Full polynomial identities: zero", stats["zero"], "nonzero", stats["nonzero"])
    print("Long image memberships over Q", stats["membership"], "pivots", stats["pivots"])
    print("Detected coefficient changes", stats["controls"])
    print("PASS")
