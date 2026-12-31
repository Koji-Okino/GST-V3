"""Check selected Sylvester minors by direct linear algebra over the prime field.

The projective gcd at w=0 concerns the reduction modulo P. It does not
assert the same gcd degree in characteristic zero or for admissible pairs.
"""
import limit
import json
from pathlib import Path
from flint import nmod_mat, nmod_poly
from bivariate139 import P

DATA = Path(__file__).resolve().parents[1] / 'data'
NODES = (1, 2, 5, 17, 1234, 99999)
LAST = (0, 212)


def read_table(name, rows, cols):
    table = json.loads((DATA / name).read_bytes())
    assert len(table) == rows
    assert all(len(row) == cols for row in table)
    assert all(type(x) is int and 0 <= x < P for row in table for x in row)
    return table


def transform(rows, w):
    """Compute w^m z^n H(2+1/w,2+1/z) with no division, including w=0."""
    m, n = len(rows)-1, len(rows[0])-1
    weights = [pow(w, m-i, P) * pow(2*w+1, i, P) % P for i in range(m+1)]
    coeff = [sum(a*b for a,b in zip(weights, col)) % P for col in zip(*rows)]
    # Homogeneous Horner evaluation gives sum coeff[j] z^(n-j) (2z+1)^j.
    h = nmod_poly([], P)
    linear = nmod_poly([1, 2], P)
    for j in range(n, -1, -1):
        h = h*linear
        h[n-j] = h[n-j]+coeff[j]
    return h


def direct(a, b, last):
    powers = list(range(435, 212, -1)) + [last]
    rows = []
    for h, first in ((a, 109), (b, 113)):
        for i in range(first, -1, -1):
            rows.append([h[j-i] if j >= i else 0 for j in powers])
    assert len(rows) == len(powers) == 224
    return int(nmod_mat(rows, P).det())


def evaluate(coeffs, w):
    value = 0
    for c in reversed(coeffs):
        value = (w*value+c) % P
    return value


def main():
    assert P == 998244353
    f = read_table('F139.json', 323, 327)
    ft = list(zip(*f))
    minors = read_table('minors139.json', 2, 72585)
    assert all(row[-1] for row in minors)
    a, b = transform(f, 0), transform(ft, 0)
    assert (a.degree(), b.degree()) == (326, 322)
    assert a.gcd(b).degree() == 212
    # In the original coordinate there are also common roots at infinity.
    raw_a = nmod_poly(f[-1], P)
    raw_b = nmod_poly(list(ft[-1]), P)
    finite = raw_a.gcd(raw_b).degree()
    infinity = min(326-raw_a.degree(), 322-raw_b.degree())
    assert (finite, infinity) == (152, 60)
    assert finite + infinity == a.gcd(b).degree()
    print('Modulo', P, 'at w=0: projective gcd degree 152 + 60 = 212.')
    for w in NODES:
        a, b = transform(f, w), transform(ft, w)
        pair = [direct(a, b, last) for last in LAST]
        assert pair == [evaluate(row, w) for row in minors], (w, pair)
        print('w', w, 'direct determinants', *pair)
    print('All twelve direct determinants agree with the two coefficient tables.')


if __name__ == '__main__':
    main()
