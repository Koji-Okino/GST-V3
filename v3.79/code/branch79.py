"""Local factor and determinant checks for GST v3.79, (8)-(11), (23), (27)-(29).

These are formal local models and polynomial identities. They make no
assumption that a global set of sextics realizes any particular model.
"""
from itertools import combinations
import resource

soft, hard = resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS,
                   (min(n for n in (soft, hard, 27_500_000_000) if n >= 0), hard))
if not __debug__:
    raise RuntimeError("Run without -O")

from sympy import QQ, field, symbols, expand, Poly, Matrix

I = tuple(range(1, 6))
edges = tuple(combinations(I, 2))
_, t = field("t", QQ)


def order(v):
    assert v
    return min(k[0] for k in v.numer) - min(k[0] for k in v.denom)


def constant_case():
    # Coordinates (z,x) with the normalized quadratic z^2 - H x^2.
    zi, zj, xi, xj, H = symbols("zi zj xi xj H")
    Q = zi*xj-zj*xi
    Ti, Tj = zi**2-H*xi**2, zj**2-H*xj**2
    E = zi*zj-H*xi*xj
    assert expand(E**2-Ti*Tj-H*Q**2) == 0
    assert expand(Ti*xj**2-2*E*xi*xj+Tj*xi**2-Q**2) == 0
    assert expand(Ti*xj-E*xi-zi*Q) == 0
    assert expand(Tj*xi-E*xj+zj*Q) == 0
    print("Symbolic normalized quadratic: 4 determinant and polar identities.")


def zero_case():
    total = minors = partial = 0
    for r in range(1, 7):
        D = t**r
        for u in range(r):
            F = t**u
            a = r-u
            for triple in (False, True):
                if triple and not u:
                    continue
                # Retained order a vanishes on the assigned class.
                # Within a class the minor before multiplication by F
                # has order r, including when u > 0.
                G = t**(u-1 if triple else r-1)
                x, y, w, T = {}, {}, {}, {}
                for i in I:
                    assigned = (i > 2) == triple
                    small = t**a*(1+i*t**u)
                    x[i], y[i] = (small, F) if assigned else (t**0, F*small)
                    w[i] = G*x[i]
                    T[i] = x[i]*y[i]/D
                    assert order(T[i]) == 0
                    if i > 2:
                        assert order(w[i]) == r-1
                m = max(min(r, order(w[i])) for i in I)
                assert a <= m and r-m <= u
                assert sum(order(w[i]) for i in I) >= 2*m
                for i, j in edges:
                    Q = (x[i]*y[j]-x[j]*y[i])/F
                    assert order(Q) == (r if (i > 2) == (j > 2) else 0)
                    DE = (x[i]*y[j]+x[j]*y[i])/2
                    assert 4*(DE**2-D**2*T[i]*T[j]) == F**2*Q**2
                    assert D*(T[i]*w[j]**2+T[j]*w[i]**2) == 2*DE*w[i]*w[j]
                    assert 2*(D*T[i]*w[j]-DE*w[i]) == -w[i]*F*Q
                    minors += 1
                total += 1
                partial += u > 0
    assert (total, partial, minors) == (36, 30, 360)
    print(f"Zero scalar: {total} local models, {partial} partial deletions, {minors} minor checks.")


def supports():
    shared = disjoint = 0
    for e, f in combinations(edges, 2):
        if set(e).intersection(f):
            i, j = sorted(set(I).difference(e, f))
            shared += 1
        else:
            i, j = e
            disjoint += 1
        assert all((i in pair) == (j in pair) for pair in (e, f))
    assert (shared, disjoint) == (30, 15)
    print(f"Two distinct tests: {shared} intersecting and {disjoint} disjoint choices.")


def multipliers():
    # For (29), compare the formula to an independent kernel calculation
    # of the remainder maps on all monomials up to degree 4-h.
    z, = symbols("z", seq=True)
    tested = 0
    for h in range(5):
        b = [Poly((z-1)**6, z, domain=QQ), Poly((z+2)**6, z, domain=QQ)]
        for r in range(7):
            for s in range(7):
                N = [Poly((z-1)**(6-r)*(z+4), z, domain=QQ),
                     Poly((z+2)**(6-s)*(z+3), z, domain=QQ)]
                columns = []
                for k in range(5-h):
                    rems = [(num*Poly(z**k, z, domain=QQ)).rem(den)
                            for num, den in zip(N, b)]
                    columns.append([p.nth(j) for p in rems for j in range(6)])
                rank = Matrix(columns).rank()
                degR = sum(den.degree()-den.gcd(num).degree() for den, num in zip(b, N))
                assert degR == r+s and 5-h-rank == max(0, 5-h-degR)
                tested += 1
    print(f"Independent polynomial multiplier matrices with repeated roots: {tested}.")
    print("Local and formal checks only. No global example.")


if __name__ == "__main__":
    constant_case()
    zero_case()
    supports()
    multipliers()
