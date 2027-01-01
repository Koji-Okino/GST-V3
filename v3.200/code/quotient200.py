"""Exact Hilbert series from weighted multiplication tables over Q.

At each positive weight w start with the direct sum of z_i B_(w-i).
After imposing the relations from smaller weights, the remaining relations
are z_i z_j b - z_j z_i b and the defining tails of weight w. Indeed the
syzygies of z_2,...,z_M in the polynomial ring are the Koszul pairs.
Use decreasing lexicographic order on monomials of the same weight.
Every omitted monomial has a smaller-weight nonstandard divisor and hence
reduces to strictly smaller labels. Free columns thus give the standard
monomials. Once their border is exhausted no higher weights can occur.
"""
from pathlib import Path
import runpy
runpy.run_path(str(Path(__file__).resolve().with_name('limit.py')))

from itertools import combinations
from math import factorial, gcd, prod
from collections import Counter
from functools import cache
from flint import fmpq, fmpq_mat, fmpz_mat, fmpz_poly


def append(m, i):
    return tuple(sorted(m + (i,), reverse=True))


def divisors(m):
    for j in set(m):
        t = list(m)
        t.remove(j)
        yield tuple(t)


def direct(M, H, standard):
    """Use every ordinary monomial multiple, including redundant tails."""
    @cache
    def monomials(n, cap):
        if n == 0:
            return ((),)
        return tuple((k,) + m for k in range(min(n, cap), 1, -1)
                     for m in monomials(n-k, k))

    @cache
    def coefficient(a, h):
        # Multiply the multinomial expansion by M^h h!.
        result = []
        for t in monomials(h, M):
            b = len(t)
            den = prod(factorial(k) for k in Counter(t).values())
            c = (factorial(h) // den) * M**(h-b) * prod(a-i*M for i in range(b))
            result.append((t, c))
        return result

    for w, normal in standard.items():
        pos = {t: j for j, t in enumerate(monomials(w, M))}
        rows = []
        for a in (H, 2*H-M):
            for h in range(a+1, w+1):
                for m in monomials(w-h, M):
                    row = [0] * len(pos)
                    for t, c in coefficient(a, h):
                        row[pos[tuple(sorted(m + t, reverse=True))]] = c
                    rows.append(row)
        if rows:
            reduced, _, rank = fmpz_mat(rows).rref()
            pivots = {next(j for j in range(len(pos)) if reduced[k, j])
                      for k in range(rank)}
        else:
            pivots = set()
        assert [t for t, j in pos.items() if j not in pivots] == normal
    return len(standard)


def series(M, H):
    assert M >= 7 and H > M and gcd(M, H) == 1
    Q = 2 * H - M
    indices = range(2, M + 1)
    standard = {0: [()]}
    basis = {()}
    multiplications = {}
    tails = {a: {0: [fmpq(1)]} for a in (H, Q)}
    w = 0
    largest = 0
    last = 0
    while w < last + M:
        w += 1
        # The H/M tail alone is a complete intersection of top (M-1)(H-1).
        assert w <= (M - 1) * (H - 1) + M
        cols = sorted(((append(t, i), i, k)
                       for i in indices for k, t in enumerate(standard.get(w-i, ()))),
                      reverse=True)
        N = len(cols)
        largest = max(largest, N)
        positions = {(i, k): j for j, (_, i, k) in enumerate(cols)}
        equations = []
        for i, j in combinations(indices, 2):
            v = w - i - j
            for k in range(len(standard.get(v, ()))):
                row = [0] * N
                for a, b, sign in ((i, j, 1), (j, i, -1)):
                    for l, c in multiplications[b, v, k]:
                        row[positions[a, l]] = sign * c
                if any(row):
                    equations.append(row)
        # Logarithmic derivative of (1 + sum z_i t^i)^(a/M).
        new = {}
        for a, table in tails.items():
            row = [0] * N
            for k, (_, i, j) in enumerate(cols):
                row[k] = fmpq((a + M)*i - M*w, M*w) * table[w-i][j]
            new[a] = row
            if w > a and any(row):
                equations.append(row)

        mat = fmpq_mat(equations) if equations else fmpq_mat(0, N)
        reduced, rank = mat.rref()
        pivots = {}
        for k in range(rank):
            j = next(c for c in range(N) if reduced[k, c])
            assert reduced[k, j] == 1
            pivots[j] = k
        free = [j for j in range(N) if j not in pivots]
        ids = {j: i for i, j in enumerate(free)}
        standard[w] = [cols[j][0] for j in free]
        assert len(standard[w]) == len(set(standard[w])) == N - rank
        for m in standard[w]:
            assert all(t in basis for t in divisors(m))
            basis.add(m)
            last = w

        proj = fmpq_mat(N, len(free))
        for j, (_, i, k) in enumerate(cols):
            if j in pivots:
                row = [(l, -reduced[pivots[j], c]) for l, c in enumerate(free)
                       if reduced[pivots[j], c]]
            else:
                row = [(ids[j], fmpq(1))]
            multiplications[i, w-i, k] = row
            for l, value in row:
                proj[j, l] = value
        assert not any((mat * proj).entries())
        for a, row in new.items():
            tails[a][w] = (fmpq_mat(1, N, row) * proj).entries()
            if w > a:
                assert not any(tails[a][w])

    border = {append(t, i) for t in basis for i in indices} - basis
    leading = {m for m in border if all(t in basis for t in divisors(m))}
    # Rebuild the complete staircase from the minimal monomial generators.
    seen = {()}
    pending = [()]
    while pending:
        parent = pending.pop()
        for i in indices:
            m = append(parent, i)
            if m in seen or m in leading:
                continue
            if all(t in seen for t in divisors(m)):
                assert sum(m) <= w
                seen.add(m)
                pending.append(m)
    assert seen == basis
    dense_count = direct(M, H, standard) if (M, H) == (7, 8) else 0
    return fmpz_poly([len(standard[n]) for n in range(last + 1)]), len(leading), largest, dense_count


def check(M, H):
    actual, count, width, dense_count = series(M, H)
    x = fmpz_poly([0, 1])
    d = H - M
    factors = [fmpz_poly([1])]
    for i in range(1, M + 1):
        factors.append(factors[-1] * (1 - x**i))
    rhs = fmpz_poly()
    for j in range(M // 2 + 1):
        ratio, rem = divmod(factors[M], factors[j] * factors[M - 2*j])
        assert rem == 0
        rhs += (1 - x) * x**(j*(d+j)) * ratio * prod(1 - x**(d+l) for l in range(j+1, M))
    assert actual * factors[M] == rhs, (M, H, actual, rhs // factors[M])
    print(M, H, 2*H-M, count, actual(1), actual.degree(), width, dense_count)


if __name__ == '__main__':
    print('M H q minimal_initial_generators dimension top largest_column_count direct_weights')
    for pair in [(7, 8), (7, 9), (7, 10), (7, 11), (8, 9), (9, 10)]:
        check(*pair)
