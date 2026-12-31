"""Characteristic-zero cross-check of the four nonlinear factors in (36).

For a root alpha of f, P(alpha,w) divides Res_z(f,P) in Q(alpha)[w]:
the latter is a nonzero constant times the product over the roots of f.
Consequently the desired gcd over Q(alpha) is unchanged if we first add
the rational gcd of the three norms. This keeps Euclidean divisions small.
No modular bounds are used. The tests, determinants and FLINT are shared
with equalx127.py.
"""
import limit
from flint import fmpq_poly as Poly, fmpz_mpoly_ctx
from equalx127 import tests, minors

z = Poly([0, 1])
ring = fmpz_mpoly_ctx.get(('z', 'w'))


def inverse(a, f):
    unit, t, _ = a.xgcd(f)
    assert unit == 1
    return t % f


def trim(a):
    while a and not a[-1]:
        a.pop()
    return a


def monic(a, f):
    if not a:
        return []
    scale = inverse(a[-1], f)
    return [u*scale % f for u in a]


def common(polynomials, f):
    """Monic gcd over Q[z]/(f). Lists of coefficients start at degree zero."""
    a = []
    for p in polynomials:
        b = trim([v % f for v in p])
        while b:
            b = monic(b, f)
            while len(a) >= len(b):
                offset, scale = len(a)-len(b), a[-1]
                for j, v in enumerate(b):
                    a[offset+j] = (a[offset+j]-v*scale) % f
                trim(a)
            a, b = b, a
    return monic(a, f)


def coefficients(P):
    assert P.degrees()[1] == P.degrees()[3] == 0
    row = [Poly() for _ in range(int(P.degrees()[2])+1)]
    for (i, _, j, _), v in P.to_dict().items():
        row[int(j)][int(i)] = v
    return row


def specialize(P, w, f):
    assert P.degrees()[3] == 0
    row = [Poly() for _ in range(int(P.degrees()[1])+1)]
    for (i, j, k, _), v in P.to_dict().items():
        j = int(j)
        row[j] = (row[j]+v*z**int(i)*w**int(k)) % f
    return row


def norm(P, f):
    # The integer resultant differs from the field norm by a rational unit.
    assert all(c.denominator == 1 for row in [f]+P for c in row.coeffs())
    F = ring.from_dict({(i, 0): int(c) for i, c in enumerate(f.coeffs()) if c})
    H = ring.from_dict({(i, j): int(c) for j, row in enumerate(P)
                        for i, c in enumerate(row.coeffs()) if c})
    a = F.resultant(H, 0)
    assert a and a.degrees()[0] == 0
    return Poly([int(a[(0, j)]) for j in range(int(a.degrees()[1])+1)])


def check():
    T = tests()
    W = list(map(coefficients, minors(T)))
    f1 = z*z-z-1
    f2 = z*z-3*z+1
    f3 = z*z-2*z-2
    f7 = 16*z**7-144*z**6+456*z**5-616*z**4+388*z**3-132*z**2-74*z+31
    for j, L in enumerate(W):
        assert L[0] % f1**3 == 0
        if j < 2:
            assert L[2] % f1 and (L[1]+f1*L[2]/5) % f1**2 == 0
        else:
            assert L[1] % f1**2 == 0 and L[2] % f1 == 0
    print('Initial forms at f1 checked.')
    for index, f, degree in [(1, f1, 4), (2, f2, 2), (3, f3, 2), (7, f7, 7)]:
        assert f.factor()[1] == [(f, 1)]
        a, b, c = (norm(row, f) for row in W)
        h = a.gcd(b).gcd(c)
        assert h.degree() == degree
        g = common([[Poly([v]) for v in h.coeffs()]]+W, f)
        if index in (1, 2):
            assert g == [Poly()]*(3-index)+[Poly([1])]
        else:
            k = 1 if index == 3 else 2
            w = (z-k)*inverse(2*z-1, f) % f
            assert g == [-w, Poly([1])]
            s = z*z % f if k == 1 else (z-(w+1)*inverse(4*w-1, f)) % f
            assert common([specialize(t, w, f) for t in T], f) == [-s, Poly([1])]
            if k == 2:
                assert (1+z-s+(4*s-4*z+1)*w) % f == 0
        print('Factor', index, 'norm gcd degree', degree, 'field gcd degree', len(g)-1)
    print('All four number-field checks passed.')


if __name__ == '__main__':
    check()
