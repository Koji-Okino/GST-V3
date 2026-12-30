"""Section 4. Compute the surviving generator weights by layer reduction.

Exact rational arithmetic. Polynomials in b_1,...,b_i,v are dictionaries
on sorted tuples of variable indices, with 0 denoting v. The v exponent
is capped at D. Final columns are scaled by nonzero constants, which
does not affect pivot indices.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from flint import fmpq as Q
from math import prod, gcd, factorial
from functools import cache
from itertools import combinations, combinations_with_replacement


def choose(q, n):
    return prod((q-k for k in range(n)), start=Q(1))/factorial(n)


def add(f, g, scale=1):
    for key, x in g.items():
        val = f.get(key, 0)+scale*x
        if val:
            f[key] = val
        else:
            f.pop(key, None)
    return f


@cache
def parts(n, bound):
    if n == 0:
        return [()]
    return [p+(k,) for k in range(1, min(n, bound)+1) for p in parts(n-k, k)]


def minimal(H, M, i):
    D, c, a = M-i, Q(M, H), Q(H, M)
    assert gcd(H, M) == 1 and i >= 1 and H*(D-1) > 2*M
    small = M <= 2*i
    cols = list(combinations_with_replacement(range(i+1, M+1) if small
                                              else range(i+2, 2*i+2), 2))
    if not small:
        cols += [(n,) for n in range(2*i+2, M+i+2)]
    n0 = H+2*i+1
    B = [0, *range(i+1, M+1)]
    blocks = {j: list(range(1, i+1) if j in (0, M) else range(i)) for j in B}

    def mul(f, g):
        h = {}
        for u, x in f.items():
            for v, y in g.items():
                if u.count(0)+v.count(0) <= D:
                    add(h, {tuple(sorted(u+v)): x*y})
        return h

    # Coefficients of U(1-vz)^c, with U obtained by truncating at i
    # the product (1+sum b_j z^j) (1-vz)^(-c).
    b = [{(): Q(1)}]+[{(j,): Q(1)} for j in range(1, i+1)]
    beta = [Q(1)]+[Q(0)]*i
    for j in range(i+1, M+1):
        p = {}
        for l in range(i+1):
            value = (-1)**(j-l)*sum(choose(-c, k-l)*choose(c, j-k)
                                     for k in range(l, i+1))
            if not l:
                beta.append(value)
            if j-l <= D and value:
                p[(0,)*(j-l)+((l,) if l else ())] = value
        b.append(p)

    @cache
    def w(n):
        if not n:
            return b[0], Q(1)
        p, ev = {}, Q(0)
        for k in range(1, min(n, M)+1):
            factor = ((1+a)*k-n)/n
            q, x = w(n-k)
            add(p, mul(b[k], q), factor)
            ev += factor*beta[k]*x
        return p, ev

    def F(n):
        return {t: x for t, x in w(n)[0].items() if 0 not in t}

    @cache
    def symbol(j, t):
        n = H+j+t
        p, ev = w(H+t)
        raw = {}
        for col in cols:
            if sum(col) != n:
                continue
            if len(col) == 1:
                v = beta[j]*ev if n > M else a*int(not j)
            elif not j:
                v = a*(a-1)/(1+int(col[0] == col[1]))
            else:
                v = a*int(j in col)
            if v:
                raw[col] = v
        return mul(b[j], p), raw

    @cache
    def selected(j, s):
        if s:
            return symbol(j, s)
        n = H+j
        p, row = symbol(0, j)
        y = add({}, p, n/(a*j-H))
        r = add({}, row, n/(a*j-H))
        for k in range(1, j):
            scalar = (n-(1+a)*k)/(a*j-H)
            if k <= i:
                add(y, mul(b[k], symbol(0, j-k)[0]), scalar)
            else:
                q, u = symbol(k, j-k)
                add(y, q, scalar)
                add(r, u, scalar)
        return y, r

    def lead(f):
        return min(f, key=lambda t: (t.count(0), t))

    def reduce_row(p, row, basis):
        p, row = p.copy(), row.copy()
        while p:
            u = lead(p)
            if u not in basis:
                break
            q, r = basis[u]
            factor = -p[u]/q[u]
            add(p, q, factor)
            add(row, r, factor)
        return p, row

    keep = [col for col in cols if sum(col) < n0]
    for n in sorted({sum(col) for col in cols if sum(col) >= n0}):
        basis, pivots = {}, {}
        # All unselected images and pair residuals vanish at v=0.
        for j in B[1:]:
            # For each row choose a basis of polynomial multiples of F.
            depth = max(0, j-i)
            for s in blocks[j]:
                g, r = selected(j, s)
                for u in parts(n-H-j-s, i):
                    p, row = reduce_row(mul({u: Q(1)}, g), r if not u else {}, basis)
                    if p and lead(p).count(0) == depth:
                        basis[lead(p)] = p, row

        def submit(p, row):
            p, row = reduce_row(p, row, basis)
            assert not p
            while row:
                u = min(row)
                if u not in pivots:
                    pivots[u] = row
                    return
                add(row, pivots[u], -row[u]/pivots[u][u])

        for j in B:
            t = n-H-j
            if j and 1 <= t < M and t not in blocks[j]:
                submit(*symbol(j, t))
            for s, t in combinations(blocks[j], 2):
                if j+2*H+s+t == n:
                    v = mul(F(H+t), selected(j, s)[0])
                    add(v, mul(F(H+s), selected(j, t)[0]), -1)
                    submit(v, {})
        keep.extend(col for col in cols if sum(col) == n and col not in pivots)
    return sorted(keep, key=lambda c: (sum(c), c))


if __name__ == '__main__':
    # Four lists from [1], kernel190.log, and four further direct kernel
    # computations by the same graded-space method over Q.
    cases = {
        (2, 3, 10): [6, 7, 8],
        (3, 5, 7): [8, 9, 10, 10, 11, 11, 12],
        (4, 7, 8): [10, 11, 12, 12, 13, 13, 14, 14, 15, 16],
        (4, 7, 9): [10, 11, 12, 12, 13, 13, 14, 14, 14, 15, 15, 16],
        (3, 4, 9): [8, 9, 10, 10, 11, 12],
        (4, 6, 11): [10, 11, 12, 12, 13, 13, 14, 14, 14, 15, 15, 16],
        (3, 3, 13): [8, 9, 10],
        (4, 5, 11): [10, 11, 12, 12, 13, 13, 14, 14, 15],
    }
    for (i, H, M), expected in cases.items():
        keep = minimal(H, M, i)
        assert list(map(sum, keep)) == expected
        print('i H M', i, H, M, 'weights', *expected)
    print(len(cases), 'layer reductions,', sum(map(len, cases.values())), 'generator weights')
