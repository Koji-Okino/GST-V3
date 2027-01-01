"""Exact simultaneous quotients from the two defining tails, over Q.

For all mixed gaps q > m with 4 <= e < m coprime and (e-1)(m-1) <= 54,
compute the full Hilbert series directly. Compare dimensions with the
number of translation classes of <e,m,q>-stable nonempty integer sets
bounded below, and top weights with twice the number of semigroup gaps.
Theorem 6 also gives a series comparison for i=j=1. Other comparisons
are finite tests. No predicted value is used to build the quotient.

The routines quotient and direct follow the two v3.201 calculations.
The first uses the smaller base. The second uses the larger base for
raw integer ranks through weight min(q+1,18).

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
from math import factorial, gcd, prod

from flint import fmpq, fmpq_poly, fmpz_mat, fmpz_poly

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


def compositions(M, H):
    # H nonnegative entries of sum M
    for bars in combinations(range(M+H-1), H-1):
        y = (-1, *bars, M+H-1)
        yield tuple(y[i+1]-y[i]-1 for i in range(H))


def classes(M, H, n, a, q):
    assert q == n*H-a*M and 2 <= a < H
    good = total = 0
    for w in compositions(M, H):
        if any(w[i:]+w[:i] < w for i in range(1, H)):
            continue
        total += 1
        least = [0]
        for i in range(H):
            least.append(least[-1]+M-H*w[i])
        assert least.pop() == 0
        assert len({b % H for b in least}) == H
        stable = all(b+q >= least[(i-a) % H] for i, b in enumerate(least))
        v = w+w
        assert stable == all(sum(v[i:i+a]) <= n for i in range(H))
        good += stable
    return total, good


def gap_count(e, m, q):
    f = e*m-e-m
    generated = {0}
    for k in range(1, f+1):
        if any(k-r in generated for r in (e, m, q)):
            generated.add(k)
    assert q in generated
    return f+1-len(generated)


def inputs(bound):
    for e in range(4, bound+1):
        for m in range(e+1, bound//(e-1)+2):
            if gcd(e, m) != 1:
                continue
            for i in range(1, m-1):
                for j in range(1, e-1):
                    q = e*m-e-m-i*e-j*m
                    if q > m:
                        yield e, m, i, j, q


def first_formula(e, m, C, good):
    """Compare the first mixed family with a series obtained from the tails."""
    from math import comb, prod
    from flint import fmpz_poly
    x = fmpz_poly([0, 1])
    F, S = (e-1)*(m-1), e+m
    A, rem = divmod(prod(1-x**(m+j) for j in range(1,e)),
                    prod(1-x**(j+1) for j in range(1,e)))
    assert not rem and S*A(1) == comb(S,e)
    B, rem = divmod((1+x**S)*(1-x+x**2)-x**(e+1)-x**(m+1), (1-x)**2)
    assert not rem
    E = fmpz_poly([1]*(e+1)) + fmpz_poly([1]*(m+1)) - 1 - x
    assert C(1) == good == A(1)-(F-1) and C.degree() == F-8
    reverse = fmpz_poly([C[F-j] for j in range(F+1)])
    assert reverse == A-B+x*E+x**5+x**7


def check(e, m, i, j, q):
    C, width = quotient(e, m, q)
    count = direct(m, e, q, min(q+1, 18), C)
    g = gap_count(e, m, q)
    orbits, good = classes(e, m, e-j-1, i+1, q)
    assert (orbits, good) == classes(m, e, m-i-1, j+1, q)
    if i == j == 1:
        first_formula(e,m,C,good)
    assert C(1) == good and C.degree() == 2*g and C[2*g] == 1
    for M, H, n, a in ((e, m, e-j-1, i+1), (m, e, m-i-1, j+1)):
        if a == 2:
            assert C.degree() == (M-1)*(H-1)-4*sum(k//n for k in range(M))
    print(e, m, i, j, q, width, count, orbits, good, C.degree(), C[2*g])
    print("C", *C)
    return C.degree()+1, count, orbits, good


def apery(M,H,n,s,q):
    """Use the bounded maximum in (38), and test the sharp shortcut."""
    assert q == n*H-s*M > max(M,H)
    p = n//gcd(n,M)
    b = [max(s*((a+k*M)//n)-k*H for k in range(p)) for a in range(M)]
    value = (M-1)*(H-1)-2*sum(b)
    assert value%2 == 0
    short = all(u == s*(a//n) for a,u in enumerate(b))
    assert short == (H >= s*((M+n-1)//n))
    if s == 2:
        assert short
    return value//2, short


def arithmetic():
    grid = tuple(inputs(180))
    failures = double = 0
    for e,m,i,j,q in grid:
        g = gap_count(e,m,q)
        a,first = apery(e,m,e-j-1,i+1,q)
        b,second = apery(m,e,m-i-1,j+1,q)
        assert g == a == b
        failures += 2-int(first)-int(second)
        double += int(not first and not second)
    assert apery(7,9,5,5,10) == (12,False)
    assert gap_count(7,9,10) == 12
    assert apery(11,13,7,7,14) == apery(13,11,6,4,14) == (26,False)
    print("Genus checks: cases, orientations, shortcut failures, both fail",
          len(grid), 2*len(grid), failures, double)


if __name__ == "__main__":
    arithmetic()
    grid = tuple(inputs(54))
    print("e m i j q max_columns direct_weights orbits stable top_C top_dimension")
    print("C coefficients start at weight zero.")
    results = [check(*x) for x in grid]
    print("cases", len(grid))
    print("squares, higher", sum(min(i, j) == 1 for e, m, i, j, q in grid),
          sum(min(i, j) > 1 for e, m, i, j, q in grid))
    print("coefficients, direct weights, orbits, stable",
          *map(sum, zip(*results)))
