"""Restrict uncentered monomials to all polynomial rings (10), at b=0.

Compare exact image ranks with the shifted factor dimensions of (11).
No relation matrices or data from the other tests are used.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))

from collections import Counter, defaultdict
from hashlib import sha256
from itertools import product
from math import prod
from flint import fmpz_mat, fmpz_mpoly_ctx


def basis(degrees, bound):
    """Enumerate every monomial once as a nondecreasing list of indices."""
    def extend(first, indices, w, k):
        yield (w, k), indices
        for i in range(first, len(degrees)):
            d, a = degrees[i]
            if w+d <= bound:
                yield from extend(i, indices+(i,), w+d, k+a)
    yield from extend(0, (), 0, 0)


def multiply(a, b):
    """Coefficient vectors in descending order, retaining leading zeros."""
    c = [0]*(len(a)+len(b)-1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i+j] = c[i+j] + x*y
    return c


def divisible(f, z):
    """Check exact monic division in the target polynomial ring."""
    f = list(f)
    for i in range(len(f)-len(z)+1):
        if f[i]:
            for j in range(len(z)-1, -1, -1):
                f[i+j] = f[i+j] - f[i]*z[j]
    return not any(f)


def component(ctx, t, M, n):
    # The independent variables are all P_r coefficients followed by the h_i.
    variables = ctx.gens()
    one, zero = ctx.constant(1), ctx.constant(0)
    z, radical = [one], [one]
    degrees = []
    for r, count in enumerate(t, 1):
        start = len(degrees)
        p = [one, *variables[start:start+count]]
        degrees.extend((i, 0) for i in range(1, count+1))
        radical = multiply(radical, p)
        for _ in range(r):
            z = multiply(z, p)
    L = M-len(degrees)
    g = multiply(radical, [zero, *variables[len(degrees):]])
    degrees.extend((i, 1) for i in range(1, L+1))
    assert len(z) == len(g) == M+1 and not g[0]
    dz = [(M-i)*z[i] for i in range(M)]
    power = [one]
    for _ in range(n):
        power = multiply(power, g)
    assert divisible(multiply(dz, g), z) and divisible(power, z)
    shift = L**2 + sum((j-i-1)*t[i]*t[j] for j in range(n) for i in range(j))
    return z[1:]+g[1:], degrees, shift, L


def check(M, n, bound, counts, digest):
    ctx = fmpz_mpoly_ctx.get(tuple(f'y{i}' for i in range(M)))
    one = ctx.constant(1)
    images = []
    expected = Counter()
    for t in product(*(range(M//r+1) for r in range(1, n+1))):
        if sum(r*c for r, c in enumerate(t, 1)) != M:
            continue
        subst, deg, W, L = component(ctx, t, M, n)
        images.append(subst)
        # Count monomials of the shifted polynomial rings directly.
        if W <= bound:
            for (w, k), _ in basis(deg, bound-W):
                expected[w+W, k+L] += 1
    counts['profiles'] += len(images)
    source = defaultdict(list)
    for degree, mon in basis([(i, a) for a in (0, 1) for i in range(1, M+1)], bound):
        source[degree].append(mon)
    for w in range(bound+1):
        for k in range(w+1):
            # Rows are source monomials. Keep only target columns that occur.
            columns, entries = {}, []
            rows = source[w, k]
            for i, mon in enumerate(rows):
                for s, subst in enumerate(images):
                    f = prod((subst[j] for j in mon), start=one)
                    for powers, c in f.terms():
                        j = columns.setdefault((s, powers), len(columns))
                        entries.append((i, j, c))
            matrix = fmpz_mat(len(rows), len(columns))
            for i, j, c in entries:
                matrix[i, j] = c
            rank = matrix.rank()
            assert rank == expected[w, k], (M, n, w, k, rank, expected[w, k])
            digest.update(f'{M} {n} {w} {k} {rank}\n'.encode('ascii'))
            counts['degrees'] += 1
            counts['zero'] += rank == 0
            counts['rows'] += len(rows)
            counts['columns'] += len(columns)
            counts['nonzeros'] += len(entries)
            counts['rank sum'] += rank


if __name__ == '__main__':
    counts, digest = Counter(), sha256()
    for M in range(1, 7):
        for n in range(1, 5):
            check(M, n, 10, counts, digest)
            counts['pairs'] += 1
    for key in ('pairs', 'profiles', 'degrees', 'zero', 'rows', 'columns',
                'nonzeros', 'rank sum'):
        print(key, counts[key])
    print('SHA-256 of M n w k rank rows', digest.hexdigest())
