"""Integer certificates for five boundary polynomials in both orientations.
Use python -B code/trace143.py. No network access is needed.
"""
from math import gcd
from pathlib import Path
import sys

import limit
root = Path(__file__).resolve().parents[1]
from endpoint137 import tests, mons, z, v, t, r, X, Y, ring, penalty
from flint import fmpz_poly, fmpz_mat

tests142 = list(tests())
columns = {e: j for j, e in enumerate(mons(9))}
assert len(tests142) == 26 and len(columns) == 55
# Each entry is the center in the first coordinate and a polynomial
# in the second coordinate. Coefficients are in ascending order.
cases = [
    (-1, [3, 1]), (-1, [3, 5]), (0, [1, 2]),
    (None, [1, -1, 1]), (None, [-1, -12, -44, -56, 56, 220, 128, 72, 21])
]


def rows_at(center, axis):
    """Write A_0 in the chosen local parameter, with the other endpoint free."""
    coord, direction = [(z, X), (v, Y)][axis]
    rows, removed = [], 0
    for _, original in tests142:
        degree = max(e[4]+e[5] for e in original.to_dict())
        entry = original
        args = [t, r, z, v, X, Y]
        if center is None:
            high = original.degrees()[axis+2]
            rev = {}
            for exponent, coefficient in original.to_dict().items():
                e = list(exponent)
                e[axis+2] = high - e[axis+2]
                rev[tuple(e)] = coefficient
            entry = ring.from_dict(rev)
            args[axis+4] = coord**3 * direction - 2*coord - coord**2
        else:
            args[axis+2] = coord + center
        entry = entry.compose(*args)
        parts = [(e[2+axis], e[3-axis], e[4], e[5], int(c))
                 for e, c in entry.to_dict().items()]
        for b, c in mons(9-degree):
            row = []
            for k, l, m, n, value in parts:
                if center is None:
                    # Triangular row changes leave only the leading multiplier.
                    k += -high + 3*(b, c)[axis] - penalty((m+b, n+c)[axis])
                row.append((k, l, columns[m+b, n+c], value))
            low = min(k for k, l, j, value in row)
            removed += low
            rows.append([(k-low, l, j, value) for k, l, j, value in row])
    assert len(rows) == 55 and removed == (63 if center is None else 0)
    return removed, rows


def denominator(center, axis, coeff):
    """Check the leading denominator on the line using reduction modulo p."""
    from flint import nmod_poly
    p = 998244353
    u = nmod_poly([0, 1], p)
    g = nmod_poly(coeff, p)
    h = 7*u**6-3*u**5-13*u**4+37*u**3-44*u**2+28*u-8
    phi = (u*(u+1)*(2*u-1)*(u*u+1)*h)**4*u**5*(u*u+1)*(2*u-1)
    assert g.degree() == len(coeff)-1 and g.gcd(phi*(u*u-1)) == 1
    if center is None:
        assert g.gcd((u-1)*(u*u-1)) == 1
        # B has degrees 58,56. The column transformation contributes 479.
        return 479 - (380, 382)[axis]
    a = center
    assert g.gcd((a-u)*((a*a-1)*u-a*a)*((u*u-1)*a-u*u)) == 1
    at = phi*((u*u-1) if axis == 0 else 1)
    order = 0
    while not at(a):
        at, rem = divmod(at, u-a)
        assert not rem
        order += 1
    assert order == (5-axis if a == -1 else 9)
    return order


def primitive(row):
    div = gcd(*row)
    return [x//div for x in row] if div > 1 else row


def norm_bound(rows, coeff, layers, target):
    """Expand multiplication in an integral power basis. Use exact left relations."""
    degree = len(coeff)-1
    lead = coeff[-1]
    # If coeff(v)=0, alpha=lead*v is integral.
    minimal = fmpz_poly([a * lead**(degree-1-i)
                         for i, a in enumerate(coeff[:-1])] + [1])
    assert minimal.factor()[1] == [(minimal, 1)]
    size = 55 * degree
    s = fmpz_poly([0, 1])
    powers = [[s**(i+j) % minimal for j in range(degree)] for i in range(23)]
    matrix = [[0]*(size*layers) for _ in range(size)]
    for i, row in enumerate(rows):
        top = max(l for k, l, j, h in row if k < layers)
        for k, l, j, b in row:
            if k >= layers:
                continue
            scale = b*lead**(top-l)
            for a, value in enumerate(powers[l]):
                for index, c in enumerate(value.coeffs()):
                    matrix[i*degree+index][k*size+j*degree+a] += scale*int(c)
    deficits = []
    while matrix[0]:
        matrix.sort(key=lambda row: max(abs(x).bit_length() for x in row[:size]))
        first = fmpz_mat([row[:size] for row in matrix])
        ker, count = first.transpose().nullspace()
        assert count > 0
        vectors = [primitive(row) for row in ker.transpose().tolist()[:count]]
        left = fmpz_mat(vectors)
        assert left * first == fmpz_mat(count, size)
        pivots = [max(j for j, x in enumerate(row) if x) for row in vectors]
        assert len(set(pivots)) == count
        deficits.append(count)
        if len(matrix[0]) == size or sum(deficits) >= target*degree:
            break
        tails = left*fmpz_mat([row[size:] for row in matrix])
        for j, tail in zip(pivots, tails.tolist(), strict=True):
            matrix[j] = primitive(tail) + [0]*size
        matrix = [row[:-size] for row in matrix]
    assert sum(deficits) >= target*degree
    return deficits


def check(center, axis, coeff, removed, rows):
    order = denominator(center, axis, coeff)
    target = order + 1 - removed
    # The octic has constant coefficient -1. Use the reciprocal root
    # for smaller entries and clear the corresponding row denominators.
    if len(coeff) == 9:
        adjusted = []
        for row in rows:
            d = max(l for k, l, j, b in row)
            adjusted.append([(k, d-l, j, b) for k, l, j, b in row])
        rows = adjusted
        coeff = [-x for x in coeff[::-1]]
    cert = norm_bound(rows, coeff, 6, target)
    label = 'infinity' if center is None else str(center)
    print(label, axis, len(coeff)-1, removed, order, target, sum(cert), cert, flush=True)


if __name__ == '__main__':
    print('center axis degree removed correction target norm_bound consecutive_deficits')
    for center in (None, -1, 0):
        for axis in (0, 1):
            removed, rows = rows_at(center, axis)
            for a, coeff in cases:
                if a == center:
                    check(center, axis, coeff, removed, rows)
    print('Verified five boundary polynomials for both F and its transpose.')
