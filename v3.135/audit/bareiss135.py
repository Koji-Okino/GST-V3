"""Check (38) on a second t-grid, keeping w indeterminate.

Use the rows of one135.py and compare with its two-variable interpolant.
For each t from -160 through -2 the determinant is computed in Z[w] by
fraction-free elimination. The degree bound in t makes the check exact.
"""

from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "code"))
import one135 as source
from flint import fmpz_poly


def coefficients(f):
    terms = []
    for (z, r, i, j), c in f.terms():
        assert z == r == 0
        terms.append((int(i), int(j), c))
    return terms


def specialize(terms, powers):
    """Substitute only the first ratio, returning a polynomial in w."""
    data = [0] * (1 + max((j for i, j, c in terms), default=-1))
    for i, j, c in terms:
        data[j] += c * powers[i]
    return fmpz_poly(data)


def determinant(matrix):
    """Bareiss elimination in Z[w] with row pivoting and exact divisions."""
    n = len(matrix)
    assert n == 14 and all(len(row) == n for row in matrix)
    sign, divisor = 1, fmpz_poly([1])
    for k in range(n - 1):
        pivot = next((i for i in range(k, n) if matrix[i][k]), None)
        if pivot is None:
            return fmpz_poly()
        if pivot != k:
            matrix[k], matrix[pivot] = matrix[pivot], matrix[k]
            sign = -sign
        row = matrix[k]
        for target in matrix[k + 1 :]:
            for j in range(k + 1, n):
                numerator = row[k] * target[j] - target[k] * row[j]
                target[j], rem = divmod(numerator, divisor)
                assert not rem
        divisor = row[k]
    return sign * matrix[-1][-1]


def main():
    rows = source.rows()
    degrees = [
        sum(max(int(f.degrees()[k]) for f in row) for row in rows)
        for k in (2, 3)
    ]
    assert degrees == [158, 152]
    interpolant = source.compute(rows)
    assert interpolant.degrees() == (0, 0, 135, 127)
    expected = coefficients(interpolant)
    entries = [[coefficients(f) for f in row] for row in rows]
    nodes = range(-160, -1)
    assert len(nodes) == degrees[0] + 1
    for t in nodes:
        powers = [t**i for i in range(degrees[0] + 1)]
        matrix = [[specialize(f, powers) for f in row] for row in entries]
        result = determinant(matrix)
        assert result == specialize(expected, powers), t
        if (t + 161) % 25 == 0:
            print(t + 161, "of", len(nodes), file=sys.stderr, flush=True)
    print("Bareiss determinants over Z[w] agree at all 159 values of t from -160 to -2.")
    print("Row bounds (158,152) certify equality in Z[t,w]. Bidegree (135,127).")
    source.reciprocal()
    source.symmetric(source.reduce(interpolant))


if __name__ == "__main__":
    main()
