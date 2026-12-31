"""Check separation by both an ordered ratio and the symmetric sum.

Call check(C,E,Y,H) with C,E,Y in one135.ring and H in Z[d].
The full residual polynomial has degree 131.
"""

from flint import fmpz, nmod_mpoly_ctx, nmod_poly
from special136 import PRIME, gcd, inverse


def table(poly, modulus):
    coeffs = [0 * modulus for _ in range(int(poly.degrees()[2]) + 1)]
    for (i, j, k, l), v in poly.terms():
        assert i == j == 0
        coeffs[int(k)][int(l)] = int(v) % PRIME
    out = [f % modulus for f in coeffs]
    inverse(out[-1], modulus)
    return out


def check(C, E, Y, H):
    assert fmpz(PRIME).is_prime()
    h = nmod_poly([int(v) % PRIME for v in H], PRIME)
    assert H.degree() == h.degree() == 131
    assert h.gcd(h.derivative()) == 1
    a, b, c = [table(poly, h) for poly in (C, E, Y)]
    linear = gcd(a, b, h)
    assert len(linear) == 2 and gcd(linear, c, h) == linear
    assert linear[1] == 1
    sigma = -linear[0]

    ring = nmod_mpoly_ctx.get(("d", "X"), PRIME)
    d, X = ring.gens()

    def lift(f):
        return ring.from_dict({(i, 0): int(v) for i, v in enumerate(f)})

    def image(poly, expected):
        g = lift(h).resultant(poly, "d")
        assert g.degrees() == (0, expected)
        v = nmod_poly([], PRIME)
        for (i, j), x in g.terms():
            assert i == 0
            v[int(j)] = int(x)
        assert v.gcd(v.derivative()) == 1

    image(X - lift(sigma), 131)
    image(X**2 - X * lift(sigma) + d, 262)
    print("Product degree 131, linear gcd in s modulo 1000003.")
    print("Squarefree images of degree 131 in s and 262 in t.")

if __name__ == '__main__':
    from records136 import curves, polynomial
    check(*curves(), polynomial())
