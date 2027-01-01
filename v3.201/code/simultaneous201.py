"""Exact simultaneous quotients from the two defining tails, over Q.

The independent input is (n,M,H), with p=M-n-1 and q=nH-M. Compute C by
homogeneous polynomial reduction. Compare the entire series to a finite
Gaussian multinomial sum. Obtain Q from the computed C via v3.200 (20).
Also compute raw integer ranks in a second presentation at low weights.

The term order is weight first. At equal weight a lexicographically SMALLER
exponent tuple (in order of increasing variable weight) means a LARGER term.
This is multiplicative, with finite weight levels. At each weight:

* Reduce by earlier monic rules, then impose the new tail equations and
  S-polynomials of that weight. Exact row reduction supplies new monic rules.
* For each least common multiple L the earlier leading divisors form a
  graph. Join divisors having a strictly smaller least common multiple
  (their difference at L already has a representation below L by induction)
  or disjoint support (the product criterion, by reducing both factors).
  Differences telescope along paths, so one spanning tree of connections
  between components suffices. Newly added leads divide no other lead.
* Thus all S-polynomials up to the current weight have representations
  below their common multiple. In any representation of an ideal member,
  a cancellation at the largest monomial can be removed with such a
  representation. Hence the surviving monomials form a basis at this weight.
  Once D consecutive spaces vanish, no higher monomial can survive because
  all variables have weights at most D. No predicted dimension is used to
  select pivots or terminate the computation.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))

from collections import Counter, defaultdict
from functools import cache
from itertools import combinations
from math import comb, factorial, gcd, prod

from flint import fmpq, fmpq_poly, fmpz_mat, fmpz_poly

CASES = {
    2: [(6, 7), (7, 8), (8, 9), (9, 10)],
    3: [(8, 7), (8, 9), (9, 7), (9, 8), (9, 10), (10, 7), (10, 9), (11, 8)],
    4: [(10, 7), (11, 6), (11, 7), (13, 7)],
    5: [(12, 5), (12, 7), (13, 6), (13, 7)],
}
X = fmpz_poly([0, 1])


def add(a, b):
    return tuple(x+y for x, y in zip(a, b))


def sub(a, b):
    return tuple(x-y for x, y in zip(a, b))


def divides(a, b):
    return all(x <= y for x, y in zip(a, b))


def subtract(row, scale, other):
    for t, c in other.items():
        value = row.get(t, 0) - scale*c
        if value:
            row[t] = value
        else:
            row.pop(t, None)


def echelon(rows):
    pivots = {}
    for row in sorted(rows, key=len):
        while row:
            m = min(row)
            if m in pivots:
                subtract(row, row[m], pivots[m])
            else:
                pivots[m] = {t: c/row[m] for t, c in row.items()}
                break
    return pivots


def representatives(leads, L):
    nodes = [a for a in leads if divides(a, L)]
    comp = {a: i for i, a in enumerate(nodes)}
    for a, b in combinations(nodes, 2):
        if tuple(map(max, a, b)) != L or add(a, b) == L:
            old = comp[b]
            for t in nodes:
                if comp[t] == old:
                    comp[t] = comp[a]
    return [nodes[k] for k in sorted(set(comp.values()))]


def quotient(D, A, q):
    """Degree D, powers A/D and q/D. The alphabet is z_2,...,z_D."""
    variables = range(2, D+1)
    unit = (0,)*(D-1)
    var = {i: tuple(int(j == i) for j in variables) for i in variables}
    basis = [{unit}]
    leads = {}  # leading monomial -> replacement terms
    tails = {a: [{unit: fmpq(1)}] for a in (A, q)}
    pairs = defaultdict(set)
    w = last = width = 0
    while w < last+D:
        w += 1
        assert w <= (D-1)*(A-1)+D  # top bound from the first power alone
        border = {add(t, var[i]) for i in variables if i <= w for t in basis[w-i]}
        standard = {t for t in border if all(
            sub(t, var[i]) in basis[w-i] for i, k in enumerate(t, 2) if k)}
        width = max(width, len(standard))
        labels = sorted(standard)
        index = {t: i for i, t in enumerate(labels)}

        # fmpq_poly is used here only as a dense vector of rational entries.
        def unpack(poly):
            return {labels[i]: c for i, c in enumerate(poly) if c}

        @cache
        def normal(m):
            if m in standard:
                return fmpq_poly([0]*index[m] + [1])
            a = next(a for a in leads if divides(a, m))
            return multiple(a, sub(m, a))

        def multiple(a, u):
            result = fmpq_poly()
            for t, c in leads[a].items():
                result += c*normal(add(t, u))
            return result

        rows = []
        for L in sorted(pairs.pop(w, set())):
            nodes = representatives(leads, L)
            if len(nodes) == 1:
                continue
            a = nodes[0]
            first = multiple(a, sub(L, a))
            for b in nodes[1:]:
                difference = multiple(b, sub(L, b)) - first
                if difference:
                    rows.append(unpack(difference))

        # Logarithmic differentiation of (1+sum z_i t^i)^(a/D).
        # Earlier coefficients can already be taken modulo the ideal.
        new = {}
        for a, table in tails.items():
            value = fmpq_poly()
            for i in variables:
                if i <= w:
                    scalar = fmpq((D+a)*i-D*w, D*w)
                    for t, c in table[w-i].items():
                        value += scalar*c*normal(add(t, var[i]))
            new[a] = unpack(value)
            if w > a and value:
                rows.append(new[a].copy())
        normal.cache_clear()
        pivots = echelon(rows)

        def replace(row):
            result = {}
            for t, c in row.items():
                if t in pivots:
                    subtract(result, -c, leads[t])
                else:
                    result[t] = result.get(t, 0) + c
            return {t: c for t, c in result.items() if c}

        for m in sorted(pivots, reverse=True):
            row = pivots[m]
            assert row.pop(m) == 1
            for a in leads:
                L = tuple(map(max, a, m))
                if L != add(a, m):
                    weight = sum(i*k for i, k in enumerate(L, 2))
                    assert weight > w
                    pairs[weight].add(L)
            leads[m] = {t: -c for t, c in replace(row).items()}
        for a, row in new.items():
            v = replace(row)
            assert w <= a or not v
            tails[a].append(v)
        basis.append(standard - set(pivots))
        if basis[-1]:
            last = w
    return fmpz_poly([len(b) for b in basis]), width


def direct(D, A, q, cutoff, C):
    """Multinomial expansion and integer ranks, without polynomial reduction."""
    @cache
    def monomials(w, least=2):
        if w == 0:
            return ((),)
        return tuple((i,)+m for i in range(least, min(D, w)+1)
                     for m in monomials(w-i, i))

    @cache
    def expansion(a, k):
        # Scale each coefficient polynomial by D^k k! to clear denominators.
        return [(t, D**(k-len(t))*prod(a-D*j for j in range(len(t))) *
                 (factorial(k)//prod(factorial(i) for i in Counter(t).values())))
                for t in monomials(k)]

    for w in range(cutoff+1):
        columns = {t: i for i, t in enumerate(monomials(w))}
        rows = [(a, k, m) for a in (A, q) for k in range(a+1, w+1)
                for m in monomials(w-k)]
        mat = fmpz_mat(len(rows), len(columns))
        for i, (a, k, m) in enumerate(rows):
            for t, c in expansion(a, k):
                mat[i, columns[tuple(sorted(m+t))]] = c
        assert len(columns)-mat.rank() == C[w], (D, A, q, w)
    return cutoff+1


def ratio(top, bottom):
    value, remainder = divmod(top, bottom)
    assert not remainder
    return value


def gaussian_sum(M, H, n):
    def counts(u, v, k):
        if k == 0:
            if v == 0:
                yield (u,)
            return
        for i in range(min(u, v//k)+1):
            for t in counts(u-i, v-i*k, k-1):
                yield t+(i,)

    f = [fmpz_poly([1])]
    for i in range(1, H+1):
        f.append(f[-1]*(1-X**i))
    result = fmpz_poly()
    for c in counts(H, M, n):
        e = sum((j-i-1)*c[i]*c[j] for j in range(1, n+1) for i in range(j))
        result += X**e * ratio(f[H], prod(f[k] for k in c))
    return ratio((1-X)*result, 1-X**H)


def cokernel(M, H, p, q, C):
    def product(start, stop):
        return prod(1-X**i for i in range(start, stop+1))

    def B(u):
        return ratio(product(H+1, H+u), product(1, u))

    A = ratio(product(H+1, H+M-1), product(2, M))
    assert all(0 <= C[w] <= A[w] for w in range(max(A.degree(), C.degree())+1))
    R = B(p)-X**(H-1)*B(p-1)-ratio(A-C, X**(q+1))
    assert R.degree() < p*H and all(t >= 0 for t in R)
    return fmpz_poly([R[p*H-1-w] for w in range(p*H)])


def check(n, M, H):
    p, q = M-n-1, n*H-M
    assert M <= 2*p and q > max(M, H) and gcd(M, H) == 1
    # Swapping the base uses inverse monic powers, valid over the whole
    # quotient including nilpotents. Use the smaller base for reduction
    # and the larger base for the separate low-weight integer matrices.
    D, A = sorted((M, H))
    C, width = quotient(D, A, q)
    count = direct(A, D, q, q+1, C)
    assert C == gaussian_sum(M, H, n)
    Q = cokernel(M, H, p, q, C)
    assert Q.degree() == p*H-q-3 and Q[Q.degree()] == 1
    assert all(Q[w] for w in range(2*p, Q.degree()+1, 2))
    if M == 2*p:
        assert Q == sum(X**i for i in range(M, M+H-2, 2))
    assert H*Q(1) == sum((-1)**j * comb(H, j) * comb(H+M-(n+1)*j-1, H-1)
                         for j in range(2, M//(n+1)+1))
    print(n, M, H, p, q, width, count, C(1), C.degree(), Q(1), Q.degree())
    print('C', *C)
    print('Q', *Q, flush=True)
    return count


if __name__ == '__main__':
    print('n M H p q max_columns direct_weights dim_C top_C dim_Q top_Q')
    print('C and Q coefficients start at weight zero.')
    total = sum(check(n, M, H) for n, pairs in CASES.items() for M, H in pairs)
    print('Full series pairs, direct weights:', sum(map(len, CASES.values())), total)
