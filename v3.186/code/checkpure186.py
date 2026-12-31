"""Recompute the ten pure-case determinants by a largest-part recursion."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name('limit.py')))
from collections import Counter
from functools import cache
from itertools import permutations
from math import factorial, gcd
from flint import fmpz_poly

M = fmpz_poly([0, 1])
ONE = fmpz_poly([1])
# Each tuple contains only parts >= 2. Powers of M_1 follow from the weight.
P2 = {(2,): 1, (): -1}
P3 = {(3,): 1, (2,): -3, (): 2}
P4 = {(4,): 1, (3,): -4, (2,): 6, (): -3}


def multiply(f, g):
    result = Counter()
    for a, c in f.items():
        for b, d in g.items():
            result[tuple(sorted(a + b))] += c*d
    return {a: c for a, c in result.items() if c}


def minor(H):
    r = 3*H
    fac = [factorial(i) for i in range(r+1)]

    def lifted(parts):
        """F(M_1^a B) = (r-wt(B)) falling a times F(B)."""
        a = parts.count(1)
        if a == 0:
            return moment(tuple(sorted(parts)))
        B = tuple(sorted(i for i in parts if i > 1))
        n = r - sum(B)
        return (fac[n] // fac[n-a])*moment(B)

    @cache
    def moment(parts):
        if not parts:
            return ONE
        # Remove the largest part. Combine repeated terms before recursion.
        j, rest = parts[-1]-1, parts[:-1]
        ans = fmpz_poly([r-H*j, H-j])*lifted(rest+(j,))
        for k in range(1, j//2+1):
            mult = 1 if 2*k == j else 2
            ans += H*mult*M*lifted(rest+(k, j-k))
        for k, count in Counter(rest).items():
            tail = list(rest)
            tail.remove(k)
            ans -= k*count*lifted(tuple(tail)+(j+k,))
        return ans

    def entry(B, tail):
        # All terms have full weight r after restoring M_1.
        return sum(c*fac[r-sum(a)-sum(tail)]*moment(tuple(sorted(a+tail)))
                   for a, c in B.items())

    eps = int(r % 2 == 0)
    n = (r-3-3*eps)//2
    common = P3 if eps else {(): 1}
    for _ in range(n-3):
        common = multiply(common, P2)
    factors = (multiply(P2, multiply(P2, P2)), multiply(P2, P4), multiply(P3, P3))
    rows = [multiply(common, f) for f in factors]
    # Replace (x^3, x P_2, P_3) by (x^3, x M_2, M_3), a unit triangular change.
    matrix = [[entry(B, v) for v in [(), (2,), (3,)]] for B in rows]
    value = fmpz_poly()
    for perm in permutations(range(3)):
        sign = (-1)**sum(a > b for i, a in enumerate(perm) for b in perm[i+1:])
        term = sign*ONE
        for row, col in zip(matrix, perm):
            term *= row[col]
        value += term
    moment.cache_clear()
    return value


def roots_from_five(poly):
    """Beyond the last tested integer use the sign of all Taylor coefficients."""
    assert poly
    shift = 5
    while True:
        translated = poly(M + shift)
        if all(a > 0 for a in translated) or all(a < 0 for a in translated):
            break
        shift *= 2
    return [i for i in range(5, shift) if poly(i) == 0], shift


def main():
    table = [(22, [15]), (29, [5, 9, 18]), (31, [21]), (38, [12, 24]),
             (40, [27]), (47, [15, 30]), (49, [33]), (56, [18, 36]),
             (58, [39]), (65, [21, 42])]
    print('H degree strict-sign shift integer roots >=5')
    values = {}
    for H, (degree, expected) in enumerate(table, 5):
        value = minor(H)
        values[H] = value
        roots, shift = roots_from_five(value)
        assert (value.degree(), roots) == (degree, expected)
        assert all(gcd(H, m) > 1 or H*m-4*H-m <= max(H, m) for m in roots)
        print(H, degree, shift, *roots, flush=True)
    print('All ten determinants pass the integer-root check')
    # Run the other implementation only after completing the independent tests.
    evaluate = run_path(str(Path(__file__).resolve().with_name('pure186.py')))['evaluate']
    for H, value in values.items():
        assert evaluate(H) == value
    assert sum(map(len, values.values())) == 445
    print('All 445 coefficients agree with pure186.py')


if __name__ == '__main__':
    main()
