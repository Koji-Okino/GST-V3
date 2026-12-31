"""Independence on the H side of the factor separation, 4 <= s <= 10.

Write C=(d-1)*a, w=C+s-1, H=1+sum h_j z^j.  Factor out h_C.
For D=b and Q the rows are
    h_mu [z^(w-|mu|)] H^(D/a),  |mu| <= w-(d-1)*D,
where |mu| is partition weight. Q=0 means that (d-1)Q>w, so Q has no rows.
The program certifies full row rank on selected columns.  The first matrix
uses an integer scaling of the multinomial formula.  The second uses the
formal derivative identity a H P' = D H' P, P=H^(D/a).
A third test evaluates the polynomials at fixed points with h_C=0.
"""
from collections import Counter
from functools import lru_cache
from hashlib import shake_256
from math import factorial, gcd, prod
from flint import nmod_mat, nmod_poly

if not __debug__:
    raise RuntimeError("Run without -O or -OO.")
P1, P2 = 65537, 1000000007
P3, NPOINTS = 1009, 144


@lru_cache(None)
def parts(w, least=1):
    if not w:
        return ((),)
    return tuple((i,) + t for i in range(least, w+1) for t in parts(w-i, i))


def configurations(s):
    # 1<=s<=a-2 and C<3(s-1). The first relation starts at (d-1)b+1.
    for d in range(2, 2+(3*(s-1)-1)//(s+2)):
        for a in range(s+2, 1+(3*(s-1)-1)//(d-1)):
            w = (d-1)*a+s-1
            top = w//(d-1)
            for b in range(a+1, top+1):
                if gcd(a, b) != 1:
                    continue
                # All b<Q<=top are gaps since top<2a and a<b<Q.
                assert top < 2*a
                for Q in (0, *range(b+1, top+1)):
                    yield d, a, b, Q


def split(n, k, delta):
    q, r = divmod(n, k)
    vals = [q]*(k-r) + [q+1]*r
    vals[0] -= delta
    vals[-1] += delta
    return tuple(vals)


@lru_cache(None)
def selected(C, s):
    w = C+s-1
    table = {}
    for p in range(s-1):
        for mu in parts(p):
            for k in (2, 3):
                for delta in (0, 1):
                    pair = split(w-p, k, delta)
                    if 1 <= min(pair) and max(pair) < C:
                        table[tuple(sorted(mu+pair))] = None
    cols = tuple(table)
    assert all(sum(t) == w and 1 <= t[0] <= t[-1] < C for t in cols)
    entries = {}
    for p in range(s-1):
        for mu in parts(p):
            entries[mu] = []
            for j, col in enumerate(cols):
                diff = list(col)
                for r in mu:
                    if r not in diff:
                        break
                    diff.remove(r)
                else:
                    entries[mu].append((j, tuple(diff)))
    return cols, entries


@lru_cache(None)
def multiplicity(t):
    return prod(factorial(c) for c in Counter(t).values())


@lru_cache(None)
def block(s, d, a, D):
    C = (d-1)*a
    w = C+s-1
    cols, entries = selected(C, s)
    first, second = [], []
    max_p = w-(d-1)*D
    assert 0 <= max_p <= s-2
    falling = [1]
    for j in range(w):
        falling.append(falling[-1]*(D-a*j))
    inv = [0]+[pow(a*n, -1, P2) for n in range(1, w+1)]

    @lru_cache(None)
    def power(t):
        if not t:
            return 1
        n = sum(t)
        return sum(((D+a)*j-a*n)*power(t[:i]+t[i+1:])
                   for i, j in enumerate(t) if not i or t[i-1] != j) * inv[n] % P2

    for p in range(max_p+1):
        for mu in parts(p):
            A, B = [0]*len(cols), [0]*len(cols)
            for j, diff in entries[mu]:
                # Scale row by a^(-len(mu)), column by a^len(col) times
                # the product of factorials of its part multiplicities.
                assert tuple(sorted(diff+mu)) == cols[j]
                factor, rem = divmod(multiplicity(cols[j]), multiplicity(diff))
                assert rem == 0
                integer = falling[len(diff)] * factor
                A[j] = integer % P1
                B[j] = power(diff)
                assert (B[j]*a**len(diff)*multiplicity(cols[j])-integer) % P2 == 0
            first.append(A)
            second.append(B)
    power.cache_clear()
    return first, second


def check(s, d, a, b, Q):
    X, Y = block(s, d, a, b)
    U, V = block(s, d, a, Q) if Q else ([], [])
    for prime, mat in ((P1, X+U), (P2, Y+V)):
        rank = nmod_mat(mat, prime).rank()
        assert rank == len(mat), (s, d, a, b, Q, prime, len(mat), rank)
    return len(X)+len(U), len(X[0])


def second_list(s):
    # Enumerate by C, first choosing Q, then b.
    out = []
    for C in range(s+2, 3*(s-1)):
        for a in range(s+2, C+1):
            if C % a:
                continue
            h = C//a
            for q in range(a+2, (C+s-1)//h+2):
                for b in range(a+1, q):
                    if gcd(a,b) == 1:
                        out.append((h+1, a, b, q if h*q<=C+s-1 else 0))
    return out


@lru_cache(None)
def points(C, s):
    # The byte stream specifies fixed points. No probability estimate is
    # needed: evaluation is linear, so full row rank proves independence.
    pts = []
    for i in range(NPOINTS):
        name = f'GST-v3.199-47-{C}-{s}-{i}'.encode('ascii')
        buf = shake_256(name).digest(2*(C-1))
        h = tuple(int.from_bytes(buf[j:j+2], 'big') % P3
                  for j in range(0, len(buf), 2))
        pts.append((1, *h, 0))
    assert len(set(pts)) == NPOINTS
    return pts


def powers(bound, j=1):
    # Enumerate multipliers h_1^e_1 ... by exponents, up to the weight bound.
    if j > bound:
        yield ()
        return
    for exponent in range(bound//j+1):
        for tail in powers(bound-j*exponent, j+1):
            yield (exponent, *tail)


@lru_cache(None)
def evaluations(s, d, a, D):
    C = (d-1)*a
    w = C+s-1
    bound = w-(d-1)*D
    assert 0 <= bound <= s-2 < C and a <= C < w < P3
    # Up to degree w the binomial denominators are units. Thus the
    # ordinary integer exponent below gives the required fractional
    # power modulo z^(w+1) over this field.
    exponent = (D * pow(a, -1, P3)) % P3
    factors = [tuple((j, t) for j, t in enumerate(mu, 1) if t)
               for mu in powers(bound)]
    assert len(set(factors)) == len(factors)
    rows = [[] for _ in factors]
    for h in points(C, s):
        polynomial = nmod_poly(list(h), P3).pow_trunc(exponent, w+1)
        for row, mu in zip(rows, factors, strict=True):
            degree = w-sum(j*t for j, t in mu)
            coefficient = int(polynomial[degree])
            row.append(coefficient * prod(h[j]**t for j, t in mu) % P3)
    return rows


def main():
    from math import isqrt
    for prime in (P1, P2, P3):
        assert all(prime % k for k in range(2, isqrt(prime)+1))
    print('Primes:', P1, P2)
    print('s cases with_Q rows max_rows max_columns')
    stats = []
    for s in range(4,11):
        cases = list(configurations(s))
        assert sorted(cases) == sorted(second_list(s))
        sizes = [check(s, *case) for case in cases]
        rows, columns = zip(*sizes)
        stats.append((len(sizes), sum(bool(case[-1]) for case in cases),
                      sum(rows), max(rows), max(columns)))
        print(s, *stats[-1], flush=True)
        block.cache_clear()
        selected.cache_clear()
        multiplicity.cache_clear()
    totals = tuple((sum if i<3 else max)(v) for i,v in enumerate(zip(*stats)))
    assert totals == (1275, 977, 36608, 112, 268)
    print('All', *totals)
    print('Both enumerations agree. Full row rank at both primes.')
    count = nrows = 0
    for s in range(4, 11):
        subtotal = 0
        for d, a, b, Q in second_list(s):
            matrix = evaluations(s, d, a, b)
            if Q:
                matrix = matrix + evaluations(s, d, a, Q)
            rank = nmod_mat(matrix, P3).rank()
            assert rank == len(matrix), (s, d, a, b, Q, P3, len(matrix), rank)
            count += 1
            subtotal += rank
        assert subtotal == stats[s-4][2]
        nrows += subtotal
        evaluations.cache_clear()
        points.cache_clear()
    assert (count, nrows) == (totals[0], totals[2])
    print('Evaluation at', NPOINTS, 'points modulo', P3,
          'confirmed full row rank:', count, 'cases,', nrows, 'rows.')


if __name__ == '__main__':
    main()
