"""Compare the uncentered filtration formula with direct rational ranks.

Take b=0: changing b simply adds b*k to the weight in auxiliary degree k.
Signed labels -i and i encode z_i and g_i, respectively.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))

from collections import Counter, defaultdict
from functools import cache
from hashlib import sha256
from itertools import product
from flint import fmpz_mat


def relations(M, n, W):
    """Ordinary monic division of Z'g and g^n by Z, dropping weights above W."""
    for linear, power, degree in ((True, 1, 2*M-1), (False, n, n*M)):
        f = defaultdict(Counter)
        if linear:
            for i in range(M):
                for j in range(1, M+1):
                    f[degree-i-j][(-i, j) if i else (j,)] += M-i
        else:
            for v in product(range(1, M+1), repeat=n):
                if sum(v) <= W:
                    f[degree-sum(v)][tuple(sorted(v))] += 1
        for a in range(degree, M-1, -1):
            for v, c in f.pop(a, {}).items():
                for i in range(1, min(M, W-degree+a)+1):
                    f[a-i][tuple(sorted((*v, -i)))] -= c
        for a, pol in f.items():
            row = [(v, c) for v, c in pol.items() if c]
            if row and degree-a <= W:
                assert all(sum(map(abs, v)) == degree-a and
                           sum(i > 0 for i in v) == power for v, _ in row)
                yield degree-a, power, row


@cache
def parts(M, w, low=1):
    if w == 0:
        return ((),)
    return tuple((i,) + u for i in range(low, min(M, w)+1)
                 for u in parts(M, w-i, i))


@cache
def monomials(M, w, k):
    return tuple(tuple(-i for i in z[::-1]) + g
                 for r in range(k, min(w, M*k)+1)
                 for g in parts(M, r) if len(g) == k for z in parts(M, w-r))


def prediction(M, n, W, K):
    """Each partition gives one shifted polynomial ring."""
    out = Counter()
    for v in parts(n, M):
        L = M-len(v)
        shift = L*L + sum(max(0, b-a-1) for a in v for b in v)
        if shift > W or L > K:
            continue
        series = Counter({(shift, L): 1})
        for size, aux in [(L, 1)] + [(m, 0) for m in Counter(v).values()]:
            for i in range(1, size+1):
                for w in range(shift+i, W+1):
                    for k in range(L+aux, K+1):
                        series[w, k] += series[w-i, k-aux]
        out.update(series)
    return out


def check(M, n, W, counts, digest, overlap=None):
    expected = prediction(M, n, W, W)
    rows = tuple(relations(M, n, W))
    for w in range(W+1):
        for k in range(w+1):
            pos = {v: i for i, v in enumerate(monomials(M, w, k))}
            pairs = [(v, row) for d, j, row in rows if d <= w and j <= k
                     for v in monomials(M, w-d, k-j)]
            a = fmpz_mat(len(pairs), len(pos))
            for r, (v, row) in enumerate(pairs):
                for u, c in row:
                    a[r, pos[tuple(sorted(u+v))]] = c
            rank = a.rank() if pairs else 0
            dim = len(pos)-rank
            assert dim == expected[w, k], (M, n, w, k, dim, expected[w, k])
            digest.update(f'{M} {n} {w} {k} {dim}\n'.encode('ascii'))
            if overlap is not None and M <= 6 and n <= 4 and w <= 10:
                overlap.update(f'{M} {n} {w} {k} {dim}\n'.encode('ascii'))
            counts['degrees'] += 1
            counts['matrices'] += bool(pairs)
            counts['zero'] += dim == 0
            counts['rows'] += len(pairs)
            counts['columns'] += len(pos)
            counts['largest'] = max(counts['largest'], len(pairs)*len(pos))


if __name__ == '__main__':
    total = Counter()
    digest = sha256()
    overlap = sha256()
    for M in range(1, 9):
        for n in range(1, 6):
            check(M, n, 16, total, digest, overlap)
            total['pairs'] += 1
        monomials.cache_clear()
    for key in ('pairs', 'degrees', 'zero', 'matrices', 'rows', 'columns', 'largest'):
        print(key, total[key])
    print('SHA-256 of M n w k dimension rows', digest.hexdigest())
    print("SHA-256 of the 1584 overlapping dimensions", overlap.hexdigest())
