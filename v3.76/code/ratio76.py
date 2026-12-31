"""Test outside ratios directly on local Pluecker minors for GST v3.76.

The input consists of polynomial columns. No common ratio is supplied.
These local models make no assertion about ten global sextics.
"""
from itertools import combinations
import resource

soft, hard = resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS,
                   (min(n for n in (soft, hard, 27_500_000_000) if n >= 0), hard))

from sympy import Poly, QQ, symbols

if not __debug__:
    raise RuntimeError("Run without -O")

z = symbols("z")
labels = (1, 2, 3, 4, 5)


def poly(f):
    return Poly(f, z, domain=QQ)


def check(edge, r, s):
    i, j = edge
    outside = tuple(k for k in labels if k not in edge)
    modulus = poly(z**(2*r))
    b = poly(z**r)

    # A finite geometric sum makes det(V_i,V_j) = (s*z)^(2r).
    V = {i: (poly(1), poly(1+s*z)),
         j: (poly(sum((-s*z)**n for n in range(2*r))), poly(1))}
    for k in outside:
        V[k] = (poly(k+1+z), poly(2*k+1+s*z**2))
    P = {(k, l): x1*y2 - x2*y1 for k, (x1, y1) in V.items()
         for l, (x2, y2) in V.items()}
    assert P[i, j] == modulus*s**(2*r)
    assert all(P[p].nth(0) != 0 for p in combinations(labels, 2) if p != edge)
    for a, c, d, h in combinations(labels, 4):
        assert P[a, c]*P[d, h] - P[a, d]*P[c, h] + P[a, h]*P[c, d] == poly(0)

    # Compute each residue separately. Each cross product vanishes to
    # exactly order 2r, so the underlying rational functions are distinct.
    def ratios():
        return [(P[j, k]*P[i, k].invert(modulus)).rem(modulus) for k in outside]

    values = ratios()
    assert values[0] == values[1] == values[2]
    for k, l in combinations(outside, 2):
        cross = P[j, k]*P[i, l] - P[j, l]*P[i, k]
        assert cross == -P[i, j]*P[k, l]
        assert cross.exquo(modulus).nth(0) != 0

    # Break one minor, preserving skew symmetry. The other two ratios
    # still agree, but the first now differs even modulo z^r.
    k = outside[0]
    P[j, k] += poly(z**(r-1))
    P[k, j] = -P[j, k]
    first, second, third = ratios()
    assert second == third == values[1]
    assert not (first-second).rem(b).is_zero


if __name__ == "__main__":
    cases = 0
    for edge in combinations(labels, 2):
        for r in range(1, 7):
            for s in (1, 2, 3):
                check(edge, r, s)
                cases += 1
    assert cases == 180
    print(f"Local Pluecker models: {cases} (10 pairs, multiplicities 1 through 6, 3 column choices).")
    print(f"Three ratios agree modulo z^(2r): {cases}. Cross products of exact order 2r: {3*cases}.")
    print(f"Perturbed-minor controls failing agreement modulo z^r: {cases}.")
