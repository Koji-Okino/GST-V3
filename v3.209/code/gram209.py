"""Dunkl Gram matrices computed on monomials over Z[c].

g_s is multiplied by s! to maintain integral coefficients. The valuation
test uses the Gram matrix and its first derivative, independently of the
triangular pairing test. All computations run with assertions enabled.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).with_name("limit.py")))

from functools import cache
from itertools import permutations, product
from math import factorial, gcd, prod
from flint import fmpz_mat, fmpz_poly as Poly

C = Poly([0, 1])
ONE = Poly([1])
ZERO = Poly([])


@cache
def partitions(n, k, maxpart):
    if not n:
        return [()] if not k else []
    return [(s,) + tail for s in range(min(maxpart, k)+1)
            for tail in partitions(n-1, k-s, s)]


@cache
def orbit(t):
    return sorted(set(permutations(t)))


def dunkl(t, i):
    """Terms of D_i x^t, using the finite geometric sum for divided differences."""
    a = t[i]
    if a:
        u = list(t)
        u[i] -= 1
        yield tuple(u), a
    for j, b in enumerate(t):
        if a != b:
            for h in range(min(a, b), max(a, b)):
                u = list(t)
                u[i], u[j] = h, a+b-1-h
                yield tuple(u), (-C if a > b else C)


def pair(s, t):
    # Simultaneous relabeling of the two monomials leaves the pairing unchanged.
    return reduced_pair(tuple(sorted(zip(s, t), reverse=True)))


@cache
def reduced_pair(pairs):
    if not pairs[0][0]:
        assert all(b == 0 for _, b in pairs)
        return ONE
    s, t = zip(*pairs)
    rest = (s[0]-1,) + s[1:]
    return sum((z*pair(rest, u) for u, z in dunkl(t, 0)), ZERO)


def gram(labels):
    return [[len(orbit(s))*sum((pair(s, u) for u in orbit(t)), ZERO)
             for t in labels] for s in labels]


@cache
def scaled_single(u):
    """Coefficient in |u|! g_{|u|}."""
    v = ONE * (factorial(sum(u)) // prod(map(factorial, u)))
    for a in u:
        for j in range(a):
            v *= j-C
    return v


@cache
def coefficient(s, t):
    """Coefficient at x^t in the scaled product indexed by s."""
    if not s:
        assert not any(t)
        return ONE
    if len(s) == 1:
        return scaled_single(t)
    val = ZERO
    for u in product(*(range(b+1) for b in t)):
        if sum(u) == s[0]:
            rem = tuple(sorted((b-a for a, b in zip(u, t)), reverse=True))
            val += scaled_single(tuple(sorted(u, reverse=True)))*coefficient(s[1:], rem)
    return val


def triangular(G, labels):
    zeros = 0
    for i, s in enumerate(labels):
        row = [coefficient(tuple(v for v in s if v), t) for t in labels]
        expected = ONE
        for j, v in enumerate(s):
            if not v:
                break
            n = len(s)-j
            expected *= factorial(v)*(-n*C)
            for h in range(1, v):
                expected *= h-n*C
        for j in range(i+1):
            assert (s == labels[j]) if i == j else (s > labels[j])
            value = sum((a*b[j] for a, b in zip(row, G)), ZERO)
            assert value == (expected if i == j else ZERO)
        zeros += i
    return zeros


def hilbert(H, M, top):
    # The free mean and the centered complete intersection.
    values = [1]+[0]*top
    for i in range(1, H+1):
        for k in range(i, top+1):
            values[k] += values[k-i]
    for j in range(M+1, M+H):
        for k in range(top, j-1, -1):
            values[k] -= values[k-j]
    return values


def valuation(G, H, M, k, dim):
    """Test the nullities over Q and over Q[t]/(t^2) at c=M/H."""
    assert gcd(H, M) == 1
    n = len(G)
    val = [M**j * H**(k-j) for j in range(k+1)]
    deriv = [0]+[j*M**(j-1)*H**(k-j+1) for j in range(1, k+1)]
    def scaled(z, v):
        assert z.degree() <= k
        return sum(a*b for a, b in zip(z, v))
    A = [[scaled(z, val) for z in row] for row in G]
    B = [[scaled(z, deriv) for z in row] for row in G]
    defect = n-fmpz_mat(A).rank()
    block = [row+[0]*n for row in A] + [b+a for b, a in zip(B, A)]
    # Each Smith factor of order h contributes min(h, 2) to the second
    # nullity. Equality of the two nullities forces h to be at most one.
    assert 2*n-fmpz_mat(block).rank() == defect == n-dim
    return defect


def check(H, top):
    numerators = [M for M in range(2, top+1) if gcd(M, H) == 1]
    dims = {M: hilbert(H, M, top) for M in numerators}
    for k in range(top+1):
        labels = partitions(H, k, k)
        G = gram(labels)
        assert all(a == b for a, b in zip(map(tuple, G), zip(*G)))
        zeros = triangular(G, labels)
        ranks = [valuation(G, H, M, k, dims[M][k]) for M in numerators]
        print(H, k, len(labels), zeros, ','.join(map(str, numerators)),
              ','.join(map(str, ranks)), flush=True)
    for fn in (orbit, partitions, coefficient, scaled_single, reduced_pair):
        fn.cache_clear()


if __name__ == "__main__":
    print("H k diagonal strict_zeros numerators determinant_valuations")
    for H in (3, 4, 5):
        check(H, 12)
