"""Supplement to (12), (22)–(26) via unscaled monomial coefficients."""
from collections import defaultdict
from fractions import Fraction as F
from functools import cache
from math import factorial, gcd, lcm, prod
from pathlib import Path
from runpy import run_path

run_path(str(Path(__file__).resolve().with_name("limit.py")))
from flint import fmpq, fmpq_mat, fmpz_mat


@cache
def coefficient(e, m, a):
    # Differentiate in one variable in (1 + sum x_i)^(m/e).
    if not any(a):
        return F(1)
    i = a.index(max(a))
    b = list(a)
    b[i] -= 1
    return coefficient(e, m, tuple(b)) * F(m - sum(b)*e, e*a[i])


def parts(n, e, low=2, t=()):
    if n == 0:
        yield tuple(t.count(i) for i in range(2, e+1))
    for i in range(low, min(n, e)+1):
        yield from parts(n-i, e, i, t+(i,))


def entry(e, m, row, col):
    a = tuple(i-j for i, j in zip(row, col))
    return F(0) if min(a) < 0 else coefficient(e, m, a)


def indices(e, m, w, low=2):
    cols = [p for j in range(1, e) for p in parts(w-m-j, e, low)]
    rows = sorted(parts(w, e, low), key=lambda t: t[::-1])
    return rows, cols


def rat(a):
    return fmpq(a.numerator, a.denominator)


def matrix(e, m, rows, cols):
    return fmpq_mat([[rat(entry(e, m, t, p)) for p in cols] for t in rows])


# At socle weight f+1 test the moments of (12) in all dependent
# examples from the range in ranks180.py. This does not assume (12).
cases = defaultdict(list)
for e in range(4, 9):
    for m in range(e+1, 17):
        if gcd(e, m) == 1:
            for r in (0, e, m):
                if m < e*m-e-m-r <= 24:
                    cases[e, m].append(r)
count = 0
for (e, m), offsets in cases.items():
    f = e*m-e-m
    rows, cols = indices(e, m, f+1)

    def scaled(q, p):
        x = [entry(e, q, t, p) for t in rows]
        den = lcm(*(a.denominator for a in x))
        return [int(a*den) for a in x]

    columns = [scaled(m, p) for p in cols]
    assert fmpz_mat(columns).rank() == len(rows)-1
    for r in offsets:
        # C1(q) X^(r/2) or C2(q) X^((r-1)/2) up to a nonzero constant.
        col = scaled(f-r, (r//2,)+(0,)*(e-2))
        assert fmpz_mat(columns+[col]).rank() == len(rows)
        count += 1
assert count == 22
print('Nonzero socle moments:', count)

for e, m, d in ((4, 6, 2), (4, 10, 1), (6, 9, 1), (8, 12, 1)):
    A = matrix(e, m, *indices(e, m, m+e+3))
    assert A.rank() == A.ncols()-d
    print('Direct kernel', e, m, d)

# By (23) only the x_e and x_2 x_e columns depend on k, both linearly.
# Three values determine the normalized determinant. Check a fourth as well.
for e, m in ((4, 14), (6, 8), (6, 10), (6, 15)):
    rows, cols = indices(e, m, m+e+3)
    assert sorted(p[-1] for p in cols if p[-1]) == [1, 1]
    R = matrix(e, m, rows, cols).transpose().rref()[0].tolist()
    piv = [next(i for i, x in enumerate(row) if x) for row in R]
    ratios = []
    for k in (0, 1, 2, 5):
        shifted = [rows[i][:-1]+(rows[i][-1]+k,) for i in piv]
        scale = prod(F(factorial(rows[i][-1]), factorial(rows[i][-1]+k)) for i in piv)
        scale *= prod(F(m+j*e, e) for j in range(1, k+1))**len(piv)
        det = matrix(e, m+e*k, shifted, cols).det() / rat(scale)
        ratios.append(det / ((m+e*k+e+1)*(m+e*k+e+3)))
    assert ratios[0] and all(v == ratios[0] for v in ratios)
    print('Shift minor', e, m, 'ratio', ratios[0])

# Use direct coefficient matrices, without the row simplification in (24).
pairs = [(8, 10), (9, 12), (10, 14), (12, 14), (14, 16)]
for e in range(8, 18):
    b = e//2+2
    for m in range(e+5, 9*e):
        if gcd(e, m) in (1, e):
            continue
        N = m+e+3
        r = next(i for i in range(3, 13) if N <= (i-1)*e+b)
        if r >= 9:
            continue
        if N >= e+(r-1)*b:
            if N <= (r-1)*e or N >= (r+1)*b:
                continue
        elif r == 4 and 2*e-3*b+1 >= 2:
            continue
        pairs.append((e, m))
assert len(pairs) == 19
for e, m in pairs:
    low = (2*e+5)//5 if m == e+2 else e//2+1
    A = matrix(e, m, *indices(e, m, m+e+3, low))
    assert A.rank() == A.ncols()
    print('High variables', e, m, 'full rank', A.ncols())
