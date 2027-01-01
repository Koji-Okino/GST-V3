"""Exact inclusion-exclusion for truncated Gaussian multinomials."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from functools import cache
from math import comb, gcd
from flint import fmpz_poly

x = fmpz_poly([0, 1])
one = fmpz_poly([1])
zero = fmpz_poly()


@cache
def gaussian(n, k):
    if k < 0 or k > n:
        return zero
    if k == 0 or n == k:
        return one
    if k > n - k:
        return gaussian(n, n - k)
    return gaussian(n - 1, k) + x ** (n - k) * gaussian(n - 1, k - 1)


@cache
def positive(H, M, d):
    """Generate all multisets recursively, peeling off the zero entries."""
    if M == 0:
        return one
    if d <= 1 or (d - 1) * H < M:
        return zero
    return sum((x ** ((H - j) * (M - j)) * gaussian(H, j)
                * positive(j, M - j, d - 1)
                for j in range((M + d - 2) // (d - 1), min(M, H) + 1)), zero)


def term(H, M, d, j):
    l = M - d * j
    t = gaussian(H + l, l) - x ** (H - j) * gaussian(H + l - 1, l - 1)
    return gaussian(H, j) * t


def check(H, M, d):
    p, q = M - d, (d - 1) * H - M
    assert q > 0 and 1 <= d <= M
    f = positive(H, M, d)
    g = sum(((-1) ** j * x ** (j * q + j * (j + 1) // 2)
             * term(H, M, d, j) for j in range(M // d + 1)), zero)
    assert f == g
    if gcd(M, H) > 1:
        return
    c, r = divmod(f, gaussian(H, 1))
    assert not r and all(i >= 0 for i in c)
    a, b = divmod(M, d-1)
    assert c.degree() == (d-1)*a*(H-a)+b*(H-2*a-1)-H+1 and c[c.degree()] == 1
    assert H*c(1) == sum((-1)**j*comb(H,j)*comb(H-1+M-j*d,H-1)
                          for j in range(M//d+1))
    a, r = divmod(gaussian(H + M - 1, M), gaussian(H, 1))
    assert not r
    b = gaussian(H + p, p) - x ** (H - 1) * gaussian(H + p - 1, p - 1)
    rev, r = divmod(x ** (q + 1) * b - a + c, x ** (q + 1))
    assert not r
    assert all(i >= 0 for i in rev)
    assert rev(1) * H == sum(
        (-1) ** j * comb(H, j) * comb(H - 1 + M - j * d, H - 1)
        for j in range(2, M // d + 1))
    if M < 2 * d:
        assert not rev
    else:
        assert all(rev[i] == 0 for i in range(q + 2)) and rev[q + 2] == 1


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required")
    total = coprime = high = 0
    for M in range(3, 28):
        for H in range(3, 23):
            for d in range(2, M + 1):
                if (d - 1) * H <= M:
                    continue
                check(H, M, d)
                total += 1
                coprime += int(gcd(H, M) == 1)
                high = max(high, M // d)
    print("Alternating sums, coprime cases, largest mark count", total, coprime, high)
