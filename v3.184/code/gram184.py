"""Exact finite Gram and Cramer checks in the three formal variables X,Y,z."""
from pathlib import Path
from runpy import run_path

run_path(str(Path(__file__).resolve().with_name("limit.py")))

from collections import Counter
from functools import cache
from math import factorial
from flint import fmpz_mpoly_ctx

X, Y, z = fmpz_mpoly_ctx.get(["X", "Y", "z"]).gens()
ONE = X**0


def partitions(n, lo=1):
    if n == 0:
        yield ()
    for i in range(lo, n + 1):
        for tail in partitions(n-i, i):
            yield (i,) + tail


def moment(parts):
    return F(tuple(sorted(parts)))


@cache
def F(parts):
    if not parts:
        return ONE
    return step(parts[0]-1, parts[1:])


def step(j, w):
    """Take one p_(j+1) out, keeping the remaining factors indexed by w."""
    if not j:
        return (X*Y - sum(w)) * F(w)
    value = (X + Y - j*z) * moment((j,) + w)
    for l in range(1, j):
        value = value + moment((l, j-l) + w)
    for i, k in enumerate(w):
        value = value - k * moment(w[:i] + (k+j,) + w[i+1:])
    return value


def exact(num, den):
    q = num // den
    assert q * den == num
    return q


def det(matrix):
    """Bareiss elimination with row swaps and checked polynomial divisions."""
    M = [row.copy() for row in matrix]
    n = len(M)
    previous, sign = ONE, 1
    for i in range(n-1):
        if not M[i][i]:
            loc = next((j for j in range(i+1, n) if M[j][i]), None)
            if loc is None:
                return 0 * ONE
            M[i], M[loc] = M[loc], M[i]
            sign = -sign
        pivot = M[i][i]
        for j in range(i+1, n):
            for l in range(i+1, n):
                M[j][l] = exact(pivot * M[j][l] - M[j][i] * M[i][l], previous)
        previous = pivot
    return sign * M[-1][-1]


def expected(parts):
    """Pair transposed boxes to express J in z=t+1/t without radicals."""
    boxes = Counter()
    c = 1
    for shape in parts:
        for d, mult in Counter(shape).items():
            c *= (-d)**mult * factorial(mult)
        for i, length in enumerate(reversed(shape)):
            for j in range(length):
                boxes[i,j] += 1

    def J(v):
        out = ONE
        for (i, j), count in boxes.items():
            assert boxes[j,i] == count
            if i == j:
                out = out * (v-i*z)**count
            elif i < j:
                out = out * (v**2-(i+j)*z*v+(i-j)**2+i*j*z**2)**count
        return out

    return c, J(X), J(Y)


def verify():
    tested = choices = 0
    for n in range(1, 13):
        for w in partitions(n):
            value = F(w)
            for i, d in enumerate(w):
                assert step(d-1, w[:i] + w[i+1:]) == value, (w, i)
                choices += 1
            tested += 1
    print("Moments through weight 12:", tested, "nonempty partitions,", choices, "factor choices")
    assert det([[0*ONE, X], [Y, z]]) == -X*Y

    parts = []
    for n in range(5):
        parts.extend(partitions(n))
        gram = [[moment(a+b) for b in parts] for a in parts]
        c, JX, JY = expected(parts)
        assert det(gram) == c * JX * JY, n
        print("Gram determinant:", n, "size", len(parts), "constant", c, flush=True)
        if n <= 3:
            for col in range(len(parts)):
                M = [row.copy() for row in gram]
                for i, w in enumerate(parts):
                    M[i][col] = X**len(w)
                exact(det(M), JX)
            print("Cramer divisibility by J_n(X):", len(parts), "columns", flush=True)


if __name__ == "__main__":
    verify()
