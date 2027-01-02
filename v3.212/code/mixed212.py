"""Exact determinant certificates for the single and double poles at k = 4N+5.

N and y are independent indeterminates.  Specialize to N=M/2, y=M/H only
after forming the polynomial matrices.  No negative factorial is used.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).with_name("limit.py").resolve()))

from functools import cache
from itertools import product
from math import prod
from flint import fmpz_mat, fmpz_mpoly_ctx, fmpz_poly

CTX = fmpz_mpoly_ctx.get(["N", "y"])
N, y = CTX.gens()
ONE = 0*N + 1
BLOCKS = {"D": ("33", "222"), "U": ("5", "23"), "V": ("6", "33"),
          "W": ("6", "24"), "X": ("7", "25"), "Y": ("7", "34")}
# Pad ordinary words with twos to length N. Q has N-1 twos and two threes.
COLS = ("", "3", "33", "4", "333", "34", "5", "3333", "334", "35", "44", "6", "Q")
DATA = (
    (5, (0, 1, 2, 4, 6, 7, 9), "5 23 3D 2UD 3UU UDD 2UUU"),
    (7, tuple(range(13)), "5 23 2X 3V 3W VX VY WX WY 3UU UUX UUY UVV"),
)


def fall(x, r):
    assert r >= 0
    return prod((x-i for i in range(r)), start=ONE)


@cache
def row(word):
    """Continue the pattern weights at j and j+1, after row normalization."""
    fixed = "".join(ch for ch in word if ch.isdigit())
    letters = [BLOCKS[ch] for ch in word if ch.isalpha()]
    L = len(letters)
    assert L <= 3
    assert all(len(b) == len(a)+1 and sum(map(int, a)) == sum(map(int, b))
               for a, b in letters)
    assert sum(map(int, fixed)) + sum(sum(map(int, a))-4 for a, _ in letters) == 5
    f = len(fixed) + word.count("D")
    j = y-f
    out = [0*ONE for _ in COLS]
    for bits in product((0, 1), repeat=L):
        l = sum(bits)
        parts = fixed + "".join(pair[b] for pair, b in zip(letters, bits))
        m = 2*(f+l) - parts.count("2")
        d = {i: parts.count(str(i)) for i in range(3, 7)}
        d[4] += N-L-j+l
        assert 0 <= d[3] <= m <= 5
        first = (j+1)*fall(j, l)*fall(N-j, L-l)
        for i, col in enumerate(COLS[:-1]):
            digit = prod(fall(d[h], col.count(str(h))) for h in range(3, 7))
            if digit:
                out[i] += first*digit*fall(2*y-m, 5-m)*fall(2*y-N+2, m-len(col)+2)
        if d[3] >= 2:
            # The shift j -> j+1 adds two twos. Q uses no fours.
            second = (j-N)*fall(j+1, l)*fall(N-j-1, L-l)
            out[-1] += d[3]*(d[3]-1) * (
                first*fall(2*y-m, 5-m)*fall(2*y-N+2, m+1)
                - second*fall(2*y+2-m, 7-m)*fall(2*y-N+2, m-1))
    return tuple(out)


def matrix(height, cols, words):
    tests = words.split()
    assert len(tests) == len(set(tests)) == len(cols) == len(set(cols))
    for t in tests:
        assert all(2 <= int(d) <= height for ch in t for d in
                   (ch if ch.isdigit() else "".join(BLOCKS[ch])))
    for i in cols:
        col = COLS[i]
        if col == "Q":
            assert height >= 7
        else:
            assert all(3 <= int(h) <= height for h in col)
            assert sum(int(h)-2 for h in col) <= 4
    return [[row(t)[i] for i in cols] for t in tests]


def bareiss(A):
    """Fraction-free elimination. Check every polynomial remainder."""
    B = [list(r) for r in A]
    sign = 1
    divisor = B[0][0]*0+1
    divisions = 0
    while len(B) > 1:
        i = next(i for i, r in enumerate(B) if r[0])
        if i:
            B[0], B[i] = B[i], B[0]
            sign = -sign
        top = B[0]
        reduced = []
        for r in B[1:]:
            new_row = []
            for u, v in zip(r[1:], top[1:]):
                q, rem = divmod(top[0]*u - r[0]*v, divisor)
                assert not rem
                divisions += 1
                new_row.append(q)
            reduced.append(new_row)
        divisor = top[0]
        B = reduced
    assert divisions == sum(i*i for i in range(len(A)))
    return sign*B[0][0], divisions


def verify_grid(A, D):
    """Second exact determinant computation on an integer interpolation grid.

    For a candidate total degree d, the nodes (N,y)=(4+i,-1-j), i+j<=d,
    determine a polynomial: remove the successive lines N=4,5,... with
    d+1,d,... points. At each node take the signed constant term of the
    characteristic polynomial of the original integer matrix.
    """
    size = len(A)
    degree = min(sum(max(int(a.total_degree()) for a in r) for r in B)
                 for B in (A, list(zip(*A))))
    assert 0 <= D.total_degree() <= degree
    count = 0
    for i in range(degree + 1):
        n = 4+i
        for j in range(degree-i+1):
            c = -1-j
            B = fmpz_mat([[a(n, c) for a in r] for r in A])
            assert (-1)**size*B.charpoly()[0] == D(n, c), (n, c)
            count += 1
    assert count == (degree+1)*(degree+2)//2
    return degree, count


def verify_factors(D, height):
    """The sole possible zero is simple, at H=7 in the larger determinant."""
    k, factors = D.factor()
    assert k and D == k*prod(q**e for q, e in factors)
    assert k == {5: -294912, 7: -19327352832}[height]
    exceptional = []
    for q, e in factors:
        assert q.total_degree() == 1 and e >= 1
        C = int(q(0, 0))
        A, B = int(q(1, 0))-C, int(q(0, 1))-C
        assert q == A*N+B*y+C
        if B == 0:
            # N >= 3 throughout, and the factor moves away from zero.
            assert A*(3*A+C) > 0
        elif height == 5:
            assert B % 5
        elif abs(B) >= 7:
            assert abs(B) in (7, 8)
            # M even makes H odd. No odd H>=7 divides 8.
            if abs(B) == 7:
                assert q == 2*N-7*y and e == 1
                exceptional.append(q)
    assert len(exceptional) == int(height == 7)
    print("constant", k, "distinct", len(factors), "multiplicity", sum(e for _, e in factors))
    for q, e in sorted(factors, key=lambda t: str(t[0])):
        print("  (" + str(q) + ")^" + str(e))


def at_seven(a):
    """Substitute N=7z, y=2z exactly, keeping z indeterminate."""
    coeff = [0]*max(int(a.total_degree())+1, 1)
    for (r, s), b in a.to_dict().items():
        r, s = int(r), int(s)
        coeff[r+s] += int(b)*7**r*2**s
    return fmpz_poly(coeff)


def witness(A, words):
    """Alternative rank-12 witness on the simple zero at H=7."""
    skip_row, skip_col = words.split().index("UUY"), COLS.index("6")
    B = [[at_seven(p) for j, p in enumerate(r) if j != skip_col]
         for i, r in enumerate(A) if i != skip_row]
    assert len(B) == 12 and all(len(r) == 12 for r in B)
    D, divisions = bareiss(B)
    k, factors = D.factor()
    assert k and D == k*prod(q**e for q, e in factors)
    # At z=N/7 coprimality forces 7 to divide the linear coefficient
    # of any vanishing primitive factor.
    assert all(q.degree() == 1 and q[1] % 7 and e > 0 for q, e in factors)
    print("H=7 delete UUY and 6, N=7z y=2z, order 12, divisions", divisions)
    print("constant", k, "degree", D.degree())
    for q, e in sorted(factors, key=lambda t: (int(t[0][1]), int(t[0][0]))):
        print("  (%dz%+d)^%d" % (q[1], q[0], e))


def main():
    for height, cols, words in DATA:
        A = matrix(height, cols, words)
        print("H=5" if height == 5 else "odd H>=7", "order", len(A))
        print("tests", words)
        print("columns", *(COLS[i] or "empty" for i in cols))
        D, divisions = bareiss(A)
        assert D
        degree, count = verify_grid(A, D)
        print("exact divisions", divisions, "degree", D.total_degree(),
              "bound", degree, "integer characteristic polynomials", count)
        verify_factors(D, height)
        if height == 7:
            witness(A, words)
    print("Two polynomial determinants and the height-seven witness verified.")


if __name__ == "__main__":
    main()
