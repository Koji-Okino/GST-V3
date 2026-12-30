"""Check the fixed example over Q(i) by Hermite interpolation at a and b."""

from collections import Counter
from fractions import Fraction
from itertools import permutations, product
from math import gcd, lcm
from pathlib import Path
from runpy import run_path

run_path(str(Path(__file__).resolve().with_name("limit.py")))


class Gaussian:
    """Gaussian rational, with rational operands promoted on demand."""

    __slots__ = ("x", "y")

    def __init__(self, x, y=0):
        self.x = Fraction(x)
        self.y = Fraction(y)

    def __eq__(self, other):
        if isinstance(other, Gaussian):
            return self.x == other.x and self.y == other.y
        return self.x == other and self.y == 0

    def __neg__(self):
        return Gaussian(-self.x, -self.y)

    def __add__(self, other):
        if isinstance(other, Gaussian):
            return Gaussian(self.x + other.x, self.y + other.y)
        return Gaussian(self.x + other, self.y)

    __radd__ = __add__

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return (-self) + other

    def __mul__(self, other):
        if isinstance(other, Gaussian):
            return Gaussian(self.x * other.x - self.y * other.y,
                            self.x * other.y + self.y * other.x)
        return Gaussian(self.x * other, self.y * other)

    __rmul__ = __mul__

    def inverse(self):
        norm = self.x * self.x + self.y * self.y
        return Gaussian(self.x / norm, -self.y / norm)

    def __truediv__(self, other):
        if isinstance(other, Gaussian):
            return self * other.inverse()
        return Gaussian(self.x / other, self.y / other)


I = Gaussian(0, 1)
ZERO = Gaussian(0)
A, B = Gaussian(2), Gaussian(3)


def phi(t):
    return 361 * (1 - t*t), t * (931 + 31*t)


def polar(v, w):
    x, y = v
    u, t = w
    return I * (x*u + y*t), x*u - y*t, x*t + y*u


def fibers():
    pairs = [
        (Gaussian(-19, -171)/82, Gaussian(19, -760)/1601),
        (Gaussian(-19, 171)/82, Gaussian(19, 760)/1601),
        (Gaussian(-19)/7, Gaussian(19)/56),
        (Gaussian(-19)/55, Gaussian(19)/6),
        (Gaussian(-1), Gaussian(1)),
        (Gaussian(-931)/31, ZERO),
    ]
    roots = []
    for target, points in zip((I, -I, 1, -1, 0, None), pairs, strict=True):
        for z in points:
            x, y = phi(z)
            assert (x != 0 and y == 0) if target is None else (y != 0 and x == target*y)
            assert z not in roots and z not in (A, B)
            j = len(roots) // 4
            assert polar((x, y), (x, y))[j] == 0
            assert polar((x, y), (-722*z, 931 + 62*z))[j] != 0
            roots.append(z)
    return roots


def jet(s, label):
    x, y = phi(s)
    L = ((x, y), (-y, x), (y, x), (x, -y))[label]
    U = (ZERO, L[0].inverse())
    K = polar((x, y), (x, y))
    derivative = polar((x, y), (-722*s, 931 + 62*s))
    signs = [v/k for v, k in zip(polar(L, L), K)]
    assert all(e*e == 1 for e in signs)
    return signs, K, [2*v for v in derivative], polar(L, U)


def integer_row(row, roots):
    # Expand each signed Q(t) into coefficients of 1, z, z^2.
    # Each list contains a constant term and twelve sign coefficients.
    columns = []
    for j, v in enumerate(row[7:10]):
        columns.append([v] + [a * (1, t, t*t)[j] for a, t in zip(row[10:], roots)])
    parts = [[c.x for c in col] for col in columns] + [[c.y for c in col] for col in columns]
    den = lcm(*(c.denominator for part in parts for c in part))
    ints = [[c.numerator * (den // c.denominator) for c in part] for part in parts]
    content = gcd(*(v for part in ints for v in part))
    assert content > 0
    return [[v // content for v in part] for part in ints]


def reduce_system(i, h, roots):
    # Columns 0..3 are the scalar value and derivative at each singleton.
    # Columns 4..6 multiply the free quartic term (z-a)^2(z-b)^2.
    # Columns 7..9 are the coefficients of Q. Columns 10..21 temporarily
    # stand for the twelve signed evaluations of Q at matching roots.
    data = [(A, B, jet(A, i), 0), (B, A, jet(B, h), 2)]
    mat = []
    for index, t in enumerate(roots):
        j = index // 4
        row = [ZERO] * 22
        for s, o, (signs, K, dK, kLU), col in data:
            # Cubic Hermite basis at s, both members divisible by (z-o)^2.
            u = (t-o) / (s-o)
            value = u*u * (1 - 2*(t-s)/(s-o))
            slope = u*u * (t-s)
            # Apply (51) to R_j = K_j S_j before interpolation.
            row[col] = (value*K[j] + slope*dK[j]) * signs[j]
            row[col+1] = slope*K[j] * signs[j]
            for power, v in enumerate((1, s, s*s)):
                row[7+power] += slope * (s-o) * kLU[j] * v
        row[4+j] = (t-A)*(t-A)*(t-B)*(t-B)
        row[10+index] = -(t-A)*(t-B)
        mat.append(row)

    # Seven sign-independent pivots leave five equations on Q.
    for j in range(7):
        pivot = next(k for k in range(j, 12) if mat[k][j] != 0)
        mat[j], mat[pivot] = mat[pivot], mat[j]
        inv = mat[j][j].inverse()
        mat[j] = [x*inv for x in mat[j]]
        for k in range(j+1, 12):
            factor = mat[k][j]
            mat[k] = [x - factor*y for x, y in zip(mat[k], mat[j])]
    assert all(v == 0 for row in mat[7:] for v in row[:7])
    return [integer_row(row, roots) for row in mat[7:]]


def mul(x, y):
    # Gaussian integers after clearing denominators.
    a, b = x
    c, d = y
    return a*c - b*d, a*d + b*c


def minor(x, y, j, k):
    a, b = mul(x[j], y[k])
    c, d = mul(x[k], y[j])
    return a-c, b-d


def rank(rows):
    rows = [r for r in rows if any(x != (0, 0) for x in r)]
    if not rows:
        return 0
    first = rows[0]
    for second in rows[1:]:
        cofactors = [minor(first, second, j, k) for j, k in ((1, 2), (2, 0), (0, 1))]
        if any(x != (0, 0) for x in cofactors):
            for third in rows:
                real = imag = 0
                for x, y in zip(cofactors, third):
                    a, b = mul(x, y)
                    real += a
                    imag += b
                if (real, imag) != (0, 0):
                    return 3
            return 2
    return 1


def group(signs):
    nonsplit = empty = 0
    for k in (0, 4, 8):
        a, b, c, d = signs[k:k+4]
        if a == b and c == d:
            if a == c:
                nonsplit += 1
            else:
                empty += 1
    if nonsplit >= 2:
        return "excluded nonsplit"
    if empty >= 2:
        return "excluded empty"
    return "retained"


def all_signs(row):
    # Precompute contributions of each matching to this row, using
    # exactly the sign order of product((-1, 1), repeat=4).
    blocks = []
    for k in (1, 5, 9):
        blocks.append([
            [sum(x*s for x, s in zip(c[k:k+4], pattern)) for c in row]
            for pattern in product((-1, 1), repeat=4)
        ])
    for left, middle, right in product(*blocks):
        values = [c[0] + x + y + z for c, x, y, z in zip(row, left, middle, right)]
        yield list(zip(values[:3], values[3:]))


def check():
    roots = fibers()
    groups = [group(sig) for sig in product((-1, 1), repeat=12)]
    counts = Counter()
    for i, h in permutations(range(4), 2):
        rows = reduce_system(i, h, roots)
        for name, *matrix in zip(groups, *(all_signs(row) for row in rows), strict=True):
            counts[name, rank(matrix)] += 1
    assert counts == {
        ("excluded empty", 2): 48, ("excluded empty", 3): 2064,
        ("excluded nonsplit", 2): 96, ("excluded nonsplit", 3): 2016,
        ("retained", 3): 44928,
    }
    print("Hermite interpolation over Q(i), total", sum(counts.values()))
    for (name, r), n in sorted(counts.items()):
        print(name, "rank", r, "count", n)


if __name__ == "__main__":
    check()
