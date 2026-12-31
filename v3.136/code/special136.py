"""Six exceptional product factors, using exact division and a modular gcd.

Call check(C,E,Y) on the three symmetric polynomials. They use the last
two slots of one135.ring for s,d. Lists are in ascending powers of s or R.
Their entries are polynomials in d reduced modulo an indicated factor.
"""

import one135 as src
from flint import fmpq_poly, fmpz, nmod_poly

PRIME = 1000003


def inverse(a, modulus):
    g, h, _ = a.xgcd(modulus)
    assert g == 1
    return h % modulus


def trim(v):
    while v and not v[-1]:
        v.pop()
    return v


def remainder(f, g, modulus):
    a = f[:]
    lead = inverse(g[-1], modulus)
    while len(a) >= len(g):
        k = len(a) - len(g)
        c = (a[-1] * lead) % modulus
        for j, x in enumerate(g):
            a[j + k] = (a[j + k] - c * x) % modulus
        trim(a)
    return a


def gcd(f, g, modulus):
    # Checking the inverses certifies each division on all components,
    # even if the modulus splits after reduction.
    while g:
        f, g = g, remainder(f, g, modulus)
    lead = inverse(f[-1], modulus)
    return [(c * lead) % modulus for c in f]


def reduce_p(v):
    coeff = [int(x) % PRIME for x in v.numer()]
    return nmod_poly(coeff, PRIME) * pow(int(v.denom()), -1, PRIME)


def specialize(poly, modulus):
    a = [fmpq_poly() for _ in range(int(poly.degrees()[2]) + 1)]
    for (i, j, k, l), c in poly.terms():
        assert i == j == 0
        a[int(k)][int(l)] = c
    return [v % modulus for v in a]


def check_s(polys, modulus, roots):
    # The proposed monic gcd divides all three in characteristic zero.
    # The modular gcd of the first two gives the reverse degree bound.
    assert modulus.denom() == 1
    assert modulus.numer().factor()[1] == [(modulus.numer(), 1)]
    one = fmpq_poly([1])
    g = [one]
    for root in roots:
        g = [0 * one] + g
        for j in range(len(g) - 1):
            g[j] = (g[j] - root * g[j + 1]) % modulus
    a, b, c = [specialize(f, modulus) for f in polys]
    assert all(not remainder(v, g, modulus) for v in (a, b, c))
    n = reduce_p(modulus)
    assert n.degree() == modulus.degree()
    am, bm = [[reduce_p(x) for x in v] for v in (a, b)]
    inverse(am[-1], n)
    inverse(bm[-1], n)
    assert gcd(am, bm, n) == [reduce_p(x) for x in g]


def octics():
    def minor(row):
        a, b, c = src.split(row, 0)
        u, v, w = src.split(src.H, 0)
        k, l, m = src.split(src.L, 0)
        return a * (v * m - w * l) - b * (u * m - w * k) + c * (u * l - v * k)

    factor = src.J * src.K * src.m**2
    f = src.exact(minor(src.F), src.P * factor * src.T)
    g = src.exact(minor(src.G), src.Q * factor * src.W)
    assert f.degrees()[:2] == g.degrees()[:2] == (0, 8)
    return f, g


def at_pair(poly, t, w, modulus):
    def powers(x, n):
        a = [fmpq_poly([1])]
        for _ in range(int(n)):
            a.append((a[-1] * x) % modulus)
        return a

    _, r, i, j = poly.degrees()
    tx, wx = powers(t, i), powers(w, j)
    out = [fmpq_poly() for _ in range(int(r) + 1)]
    for (k, l, a, b), c in poly.terms():
        assert k == 0
        out[int(l)] += c * tx[int(a)] * wx[int(b)]
    return trim([x % modulus for x in out])


def check(C, E, Y):
    assert fmpz(PRIME).is_prime()
    polys = C, E, Y
    d = fmpq_poly([0, 1])
    quartic = 4*d**4 - 24*d**3 + 45*d**2 - 26*d + 5
    sextic = 9*d**6 - 57*d**5 + 208*d**4 - 449*d**3 + 480*d**2 - 209*d + 31
    h = ((-6*d**3 + 19*d**2 - 19*d + 4) * inverse(-9*d**2 + 19*d - 6, sextic)) % sextic
    assert not (h*h + 3) % sextic
    t6 = (3 - h) / 6
    w6 = (d * inverse(t6, sextic)) % sextic
    assert not (3*t6*t6 - 3*t6 + 1) % sextic
    f, g = octics()
    for label, modulus, count, pair, forbidden in [
        ("d-3", d-3, 2, None, None),
        ("2d-3", 2*d-3, 1, None, None),
        ("d^2-d+1", d*d-d+1, 1, (d+1, (d+1)/3), src.P),
        ("d^2-d-1", d*d-d-1, 0, (1-d, -1-d), src.Q),
        ("quartic", quartic, 1, None, None),
        ("sextic", sextic, 0, (t6, w6), src.Q),
    ]:
        # Every occurrence of s=d+1 contradicts (t-1)(w-1) != 0.
        roots = [d+1] * count
        if pair:
            t, w = pair
            assert not (t*w-d) % modulus
            roots.append(t+w)
            a, b, c = [at_pair(v, t, w, modulus) for v in (f, g, forbidden)]
            assert len(c) == 2
            common = gcd(a, b, modulus)
            assert common == [(c[0] * inverse(c[1], modulus)) % modulus, fmpq_poly([1])]
        check_s(polys, modulus, roots)
        name = "P" if forbidden is src.P else "Q" if forbidden is src.Q else "-"
        print(label, "s-gcd degree", len(roots), "s=d+1 multiplicity", count, "R-gcd associate", name)
    print("Six exceptional product factors excluded.")

if __name__ == '__main__':
    from records136 import curves
    check(*curves())
