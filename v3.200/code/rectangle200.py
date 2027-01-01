"""Exact checks in the elementary generators and, separately, on labelled roots."""
from pathlib import Path
import runpy
runpy.run_path(str(Path(__file__).resolve().with_name('limit.py')))

from collections import Counter, defaultdict
from fractions import Fraction
from functools import cache
from math import factorial, gcd, prod
from flint import fmpz_mat


@cache
def parts(p, n, low=1):
    """Monomials of weight n in d_1,...,d_p."""
    if n == 0:
        return ((),)
    return tuple((j,) + v for j in range(low, min(n, p) + 1)
                 for v in parts(p, n - j, j))


@cache
def rectangle(p, s, n):
    if n == 0:
        return 1
    if n < 0 or not p or not s:
        return 0
    return rectangle(p - 1, s, n) + rectangle(p, s - 1, n - p)


@cache
def elementary(p, n, gamma):
    # Multiply [z^n](1 + sum d_j z^j)^gamma by n! den(gamma)^n.
    a, b = gamma.as_integer_ratio()
    falling = [1]
    for j in range(n):
        falling.append(falling[-1] * (a - j * b))
    return tuple(falling[len(v)] * b**(n - len(v)) * factorial(n) //
                 prod(factorial(c) for c in Counter(v).values())
                 for v in parts(p, n))


def defining_rows(p, s, theta, n, tests, counts):
    # Use all available tail coefficients, including redundant ones.
    pos = {v: j for j, v in enumerate(parts(p, n))}
    rows = []
    for h in range(s + 1, n + 1):
        for m in parts(p, n - h):
            row = [0] * len(pos)
            for v, coeff in zip(parts(p, h), elementary(p, h, theta), strict=True):
                row[pos[tuple(sorted(m + v))]] = coeff
            rows.append(row)
    rank = fmpz_mat(rows).rank() if rows else 0
    assert rank + rectangle(p, s, n) == len(pos)
    counts['spaces'] += 1
    for gamma, cutoff, _ in tests:
        gain = fmpz_mat(rows + [list(elementary(p, n, gamma))]).rank() - rank
        assert gain == int(n <= cutoff), (p, s, theta, gamma, n, gain)
        counts['nonzero' if gain else 'zero'] += 1


@cache
def powers(p, n):
    """All exponents on p labelled root variables, including zero exponents."""
    if p == 1:
        return ((n,),)
    return tuple((k,) + v for k in range(n + 1) for v in powers(p - 1, n - k))


@cache
def divided_differences(p, n, i):
    # Each column describes d/du_i and sum_{j != i} (1-s_ij)/(u_i-u_j)
    # on a degree n monomial, with no parameter or predicted cutoff.
    positions = {t: j for j, t in enumerate(powers(p, n - 1))}
    columns = []
    for t in powers(p, n):
        a = t[i]
        v = list(t)
        v[i] -= 1
        derivative = positions[tuple(v)] if a else 0
        differences = Counter()
        for j, b in enumerate(t):
            if j == i or a == b:
                continue
            v = list(t)
            for k in range(min(a, b), max(a, b)):
                v[i], v[j] = k, a + b - 1 - k
                differences[positions[tuple(v)]] += 1 if a > b else -1
        columns.append((a, derivative, tuple(differences.items())))
    return tuple(columns)


def dunkl(p, s, theta, tests, counts):
    # Transpose the individual monomial operators, starting at evaluation at 0.
    H, M = theta.as_integer_ratio()

    @cache
    def functional(alpha):
        if not any(alpha):
            return (1,)
        i = next(j for j, v in enumerate(alpha) if v)
        rest = list(alpha)
        rest[i] -= 1
        previous = functional(tuple(rest))
        return tuple(M * a * previous[d] - H * sum(c * previous[j] for j, c in diff)
                     for a, d, diff in divided_differences(p, sum(alpha), i))

    for gamma, n, grid in tests:
        if grid is None:
            a, b = s, 0
        else:
            a, b = grid
        alpha = (s,) * b + (a,) * (p - b)
        assert sum(alpha) == n
        # Expand each (1-u_i z)^gamma separately, independently of the d_j.
        A, B = gamma.as_integer_ratio()
        f = [1]
        for j in range(n):
            f.append(f[-1] * (B * j - A))
        numerator = sum(c * (factorial(n) // prod(factorial(i) for i in t))
                        * prod(f[i] for i in t)
                        for t, c in zip(powers(p, n), functional(alpha), strict=True))
        actual = Fraction(numerator, factorial(n) * (B * M)**n)
        expected = prod(j + i * theta - gamma for j in range(a) for i in range(p))
        if grid is not None:
            expected *= prod((i - b) * theta for i in range(b))
            expected *= prod(h - (p - c) * theta
                             for h in range(1, s - a) for c in range(b))
        assert actual == expected != 0, (p, s, theta, gamma, actual, expected)
        counts['grid' if grid is not None else 'outside'] += 1
        counts['positive' if actual > 0 else 'negative'] += 1
    functional.cache_clear()


def check():
    counts = Counter()
    for p in range(1, 5):
        for s in range(1, 5):
            for H in range(1, 8):
                for M in range(p + 1, 8):
                    if gcd(H, M) != 1:
                        continue
                    theta = Fraction(H, M)
                    tests = [(a + b * theta, a * p + b * (s - a), (a, b))
                             for a in range(s) for b in range(p)]
                    tests += [(g, p * s, None) for g in (Fraction(-1), Fraction(s), p * theta)]
                    assert len(set(g for g, _, _ in tests)) == p * s + 3
                    counts['rectangles'] += 1
                    for n in range(p * s + 2):
                        defining_rows(p, s, theta, n, tests, counts)
                    dunkl(p, s, theta, tests, counts)
        elementary.cache_clear()
        divided_differences.cache_clear()
    print('Rectangles, homogeneous spaces', counts['rectangles'], counts['spaces'])
    print('Integer rank tests, nonzero, zero', counts['nonzero'] + counts['zero'],
          counts['nonzero'], counts['zero'])
    print('Dunkl products, grid, outside', counts['grid'] + counts['outside'],
          counts['grid'], counts['outside'])
    print('Positive, negative', counts['positive'], counts['negative'])


def exponents(n, p):
    if p == 1:
        yield (n,)
        return
    for i in range(n + 1):
        for rest in exponents(n - i, p - 1):
            yield (i,) + rest


def forward(poly, i, H, M):
    """Apply M D_i. Combine swapped terms before dividing their difference."""
    result = defaultdict(int)
    for powers, coeff in poly.items():
        r = powers[i]
        if r:
            v = list(powers)
            v[i] -= 1
            result[tuple(v)] += M * r * coeff
        for j, t in enumerate(powers):
            if r == t:
                continue
            v = list(powers)
            v[i], v[j] = t, r
            twin = tuple(v)
            if t > r and twin in poly:
                continue  # the larger exponent at i handles the pair
            scale = H * (poly.get(twin, 0) - coeff) * (1 if r > t else -1)
            if scale:
                for k in range(min(r, t), max(r, t)):
                    v[i], v[j] = k, r + t - k - 1
                    result[tuple(v)] += scale
    return result


def value(p, s, H, M, a, b):
    n = a * p + b * (s - a)
    # Coefficients of (1-u z)^gamma scaled at degree j by j! M^j.
    f = [1]
    for j in range(n):
        f.append(f[-1] * (j * M - a * M - b * H))
    scale = factorial(n)
    poly = {
        v: (scale // prod(factorial(t) for t in v)) * prod(f[t] for t in v)
        for v in exponents(n, p)
    }
    # Exhaust one variable at a time, instead of grouping distinct operators.
    for i in range(p):
        for _ in range(s if i < b else a):
            poly = forward(poly, i, H, M)
    return Fraction(poly.get((0,) * p, 0), scale * M**(2 * n))


def check_forward():
    count = 0
    cases = [(5, 4, 7, 8), (5, 3, 13, 7), (6, 3, 8, 7), (3, 9, 1, 100),
             (2, 16, 19, 7), (4, 5, 9, 5), (1, 30, 3, 2)]
    for p, s, H, M in cases:
        assert gcd(H, M) == 1 and M > p
        theta = Fraction(H, M)
        for a in range(s):
            for b in range(p):
                gamma = a + b * theta
                expected = prod(j + i * theta - gamma for j in range(a) for i in range(p))
                expected *= prod((i - b) * theta for i in range(b))
                expected *= prod(h - (p - c) * theta
                                 for h in range(1, s - a) for c in range(b))
                actual = value(p, s, H, M, a, b)
                assert actual == expected != 0, (p, s, H, M, a, b, actual, expected)
                count += 1
    assert count == 162
    print('Forward Dunkl products, rectangles, grid points', len(cases), count)


if __name__ == '__main__':
    check()
    check_forward()
