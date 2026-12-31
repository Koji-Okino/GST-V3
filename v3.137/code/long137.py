"""Fourth-weight tests for AGkbMi by ordinary polynomial long division.

Polynomials in X are lists in descending degree, with coefficients stored
as sparse integer polynomials using the labels of cubic135.  Four new
parameters, labels 60 through 63, give the coefficients at X^5.  The
functions do not require the search software or an algebra system.
"""
from itertools import product
from math import gcd, prod

import cubic135 as c


def contrasts():
    """Reconstruct the primitive rows from four coefficients."""
    for i, j, k, l in product(range(-2, 3), repeat=4):
        m = -i - j - k - l
        v = (i, j, k, l, m)
        if abs(m) > 2 or gcd(*v) != 1 or next(a for a in v if a) < 0:
            continue
        b = dict(zip("ABFGHIJKLMNO", (i, j, i + j, i + k, i + l, i + m,
                                    j + k, j + l, j + m, k + l, k + m, l + m),
                     strict=True))
        yield v, b


def multiply(f, g):
    fg = [{} for _ in range(len(f) + len(g) - 1)]
    for i, a in enumerate(f):
        for j, b in enumerate(g):
            fg[i + j] = c.add(fg[i + j], c.mul(a, b))
    return fg


def build():
    # The upper-case subscripts identify marks, independently of signs.
    # I is the last (negative) mark.  In the coordinate at this pole,
    # the finite signed order is agKBm.  The leading scale is positive.
    marks = dict(zip("AGKBM", [{}, *(c.unit(i) for i in range(1, 5))]))
    signs = dict(zip(marks, (-1, -1, 1, 1, -1)))
    one = {(): 1}
    strict, equal = [], []
    for n, (v, b) in enumerate(contrasts(), 1):
        assert (v, b) == c.rows[n-1][:2]
        divisor = [one]
        for name, x in marks.items():
            if not b[name]:
                divisor = multiply(divisor, [one, c.scl(-1, x)])
        for i, name in enumerate("FHJLNO"):
            if not b[name]:
                divisor = multiply(divisor, [one, c.scl(-1, c.unit(5+i)), c.unit(30+i)])
        degree = 9 - (len(divisor) - 1)
        assert degree == c.rows[n-1][2] + (0 if b["I"] else 2)
        if degree > 4:
            continue

        def linear(start):
            return c.add(*(c.scl(t, c.unit(start+j)) for j, t in enumerate(v[:4])))

        # Only X^9,...,X^5 can affect the five leading quotient slots.
        f = [c.scl(b["I"], one), c.scl(-b["I"], c.unit(11)),
             linear(40), c.scl(-1, linear(50)), linear(60)]
        quotient = []
        for r in range(5):
            lead = f[r]
            quotient.append(lead)
            for j in range(5-r):
                f[r+j] = c.sub(f[r+j], c.mul(lead, divisor[j]))
            assert not f[r]
        if degree < 4:
            # The coefficient at X^(degree-4) must vanish.
            if quotient[4]:
                equal.append(quotient[4])
            continue
        for i, (name, x) in enumerate(marks.items()):
            if b[name]:
                value = {}
                for coeff in quotient:
                    value = c.add(c.mul(value, x), coeff)
                # Hidden quadratics are positive on the real axis.
                divisor_sign = prod(c.sgn(i-j) for j, name2 in enumerate(marks) if not b[name2])
                value_sign = c.sgn(b[name]) * signs[name] * divisor_sign
                strict.append(c.scl(value_sign, value))
    assert n == 165 and (len(strict), len(equal)) == (84, 20)
    return strict, equal


if __name__ == "__main__":
    A4, B4 = build()
    print("AGkbMi long division, strict and equality counts", len(A4), len(B4))
