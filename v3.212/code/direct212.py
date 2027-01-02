"""Rational subset checks for the two polynomial matrices.

The comparison shares the word lists and target polynomials in mixed212.py.
The test below uses integer configurations only. It goes back to monomial
coefficients and scales each column before taking the alternating sum.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).with_name("limit.py").resolve()))

from fractions import Fraction as R
from functools import cache
from itertools import product
from math import factorial, gcd, prod

reference = run_path(str(Path(__file__).with_name("mixed212.py").resolve()))

# Independent part and multiplier encodings. The special column Q is last.
BLOCKS = {"O": ((4,), (2, 2)), "D": ((3, 3), (2, 2, 2)),
          "U": ((5,), (2, 3)), "V": ((6,), (3, 3)), "W": ((6,), (2, 4)),
          "X": ((7,), (2, 5)), "Y": ((7,), (3, 4))}
DIGITS = ((), (3,), (3, 3), (4,), (3, 3, 3), (3, 4), (5,), (3, 3, 3, 3),
          (3, 3, 4), (3, 5), (4, 4), (6,))


@cache
def falling(x, n):
    assert n >= 0
    return prod((x-i for i in range(n)), start=R(1))


def counts(parts):
    assert all(2 <= i <= 7 for i in parts)
    return tuple(parts.count(i) for i in range(2, 8))


def multiplier(i, n):
    if i == 12:
        return (2,)*(n-1) + (3, 3)
    tail = DIGITS[i]
    assert len(tail) <= n
    return (2,)*(n-len(tail)) + tail


def evaluate(p, n, c):
    return sum(int(a)*n**int(i)*c**int(j) for (i, j), a in p.to_dict().items())


@cache
def scaled(d, m, c, cutoff):
    # At d, the coefficient in e^m g_{k-w(m)} is (c)_{|d-m|}/(d-m)!.
    diff = tuple(a-b for a, b in zip(d, m))
    if min(diff) < 0:
        return R(0)
    coeff = falling(c, sum(diff))/prod(map(factorial, diff))
    return coeff*prod(map(factorial, d))/falling(c, sum(d)-cutoff+1)


def alternate(n, h, word, order, tuples):
    """Use all 2^order labelled subsets, with ordinary blocks included."""
    fixed = tuple(int(t) for t in word if t.isdigit())
    letters = [BLOCKS[t] for t in word if t.isalpha()]
    L = len(letters)
    assert L <= order
    blocks = letters + [BLOCKS["O"]]*(order-L)
    base = len(fixed) + sum(len(pair[0]) for pair in blocks)
    c = R(2*n, h)
    total = [R(0)]*len(tuples)
    subsets = 0
    for bits in product((0, 1), repeat=order):
        parts = fixed + tuple(i for pair, b in zip(blocks, bits) for i in pair[b])
        assert len(parts) == base+sum(bits) and max(parts) <= h
        assert sum(parts) == 4*n+5
        d = counts(parts)
        sign = (-1)**sum(bits)
        for i, m in enumerate(tuples):
            total[i] += sign*scaled(d, m, c, order)
        subsets += 1
    assert subsets == 2**order
    return total, subsets, base, L


def rank(rows):
    """Ordinary Gaussian elimination over the rationals, including rectangular cases."""
    A = [list(r) for r in rows]
    s = 0
    for j in range(len(A[0])):
        i = next((i for i in range(s, len(A)) if A[i][j]), None)
        if i is None:
            continue
        A[i], A[s] = A[s], A[i]
        for t in range(s+1, len(A)):
            if A[t][j]:
                b = A[t][j]/A[s][j]
                A[t] = [x-b*y for x, y in zip(A[t], A[s])]
        s += 1
    return s


def case(n, h):
    c = R(2*n, h)
    height, columns, words = reference["DATA"][int(h >= 7)]
    assert height <= h
    cols = [i for i in columns if n >= 4 or i != 7]
    tests = words.split()
    parts = [multiplier(i, n) for i in cols]
    assert all(max(m) <= h and sum(m) <= 2*n+4 for m in parts)
    tuples = [counts(m) for m in parts]
    matrix = []
    subsets = 0
    for t in tests:
        vals, count, base, L = alternate(n, h, t, n, tuples)
        subsets += count
        j = c+n-base
        norm = falling(j, n+1)/((-1)**n*factorial(n))
        norm *= (j+1)*falling(n, L)*falling(2*c-n+2, 2)*falling(2*c, 5)/falling(2*c, n)
        assert norm
        polynomials = reference["row"](t)
        assert [v*norm for v in vals] == [evaluate(polynomials[i], n, c) for i in cols]
        matrix.append(vals)

    observed = rank(matrix)
    assert observed == len(cols) - int(h == 7)
    if h >= 7:
        assert rank([r[:-1] for r in matrix]) == observed-1
    if h == 7:
        # The 12-row witness is also tested after removing any formal column.
        witness = [[v for i, v in zip(cols, r) if i != 11]
                   for t, r in zip(tests, matrix) if t != "UUY"]
        assert rank(witness) == observed

    # One order higher, U detects the all-two multiplier but kills Q.
    top = [counts((2,)*(n+1)), counts(multiplier(12, n))]
    vals, extra, _, _ = alternate(n, h, "U", n+1, top)
    assert vals[0] and not vals[1]
    print(n, h, len(tests), len(cols), observed, subsets, extra)
    return len(tests), len(cols)*len(tests), subsets, extra


def main():
    assert tuple("".join(map(str, m)) for m in DIGITS) + ("Q",) == reference["COLS"]
    print("N H rows columns rank matrix_subsets upper_U_subsets")
    totals = []
    for h in (5, 7, 9, 11, 13):
        for n in range(3, 8):
            M = 2*n
            if gcd(M, h) != 1 or (M-3)*h-2*M <= max(M, h):
                continue
            totals.append(case(n, h))
            scaled.cache_clear()
    assert len(totals) == 20
    rows, entries, subsets, extra = map(sum, zip(*totals))
    print("Matrices rows entries signed_subsets", len(totals), rows, entries, subsets)
    print("Upper U tests entries signed_subsets", len(totals), 2*len(totals), extra)
    print("Total signed subsets", subsets+extra)


if __name__ == "__main__":
    main()
