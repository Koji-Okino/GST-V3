"""Integer polynomial comparisons for (15), (20) and (21).

All divisions have zero remainder in Z[x]. The marked sums use (15) and
sum their infinite geometric tails exactly. The finite ranges here check
the derivations but are not used to establish the general identities.
"""
from collections import Counter
from functools import cache
from math import prod
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError("Run without -O or -OO.")
run_path(str(Path(__file__).resolve().with_name("limit.py")))

from flint import fmpz_poly

x = fmpz_poly([0, 1])
one, zero = x**0, fmpz_poly([])
t = x**2
g = 1+x


@cache
def W(n):
    return W(n-1)*(1-x**n) if n else one


def exact(a, b):
    q, r = divmod(a, b)
    assert not r and b
    return q


@cache
def ratio(n, j):
    return exact(W(n), W(j))


def partitions(n, cap):
    if not n:
        yield ()
    for i in range(1, min(n, cap)+1):
        for tail in partitions(n-i, i):
            yield (i,) + tail


def check_mass(n):
    # Clear W_n on both sides. The row r=-1 has empty right sum.
    terms = []
    for parts in partitions(n, n):
        den = prod((W(m) for m in Counter(parts).values()), start=one)
        exponent = sum(i*a for i, a in enumerate(parts))
        terms.append((parts, t**exponent * exact(W(n), den)))
    for r in range(-1, n+1):
        left = zero
        if r >= 0:
            for parts, base in terms:
                left += base * t**sum(max(a-r, 0) for a in parts)
        right = sum(((g if i > j else one) * t**(n-i) * ratio(n, n-i-j)
                     for i in range(r+1) for j in range(min(i, n-i)+1)), zero)
        assert left == right, (n, r)
    return len(terms)


def check_star(p):
    # Scale w*S by (1-t)W_p. Keep the i,j indices of (15), n=i+j+R.
    # Once i=p+1, each surviving j satisfies j<i and the ratio is t.
    N = p+1
    left = zero
    for i in range(N+1):
        for j in range(i+1):
            for R in range(N):
                n = i+j+R
                if i <= n-N:  # Removed by the B_n(n-N) subtraction.
                    continue
                term = t**n * (g if i > j else one) * t**(n-i) * ratio(p, R)
                left += term if i == N else (1-t)*term
    phi = (1+x**3)*sum((x**(4*i+6*j) * ratio(p, i)
                        for i in range(N) for j in range(N-i)), zero)
    assert left == phi, p


def check_pair(p, M):
    # Scale w^2*P by g(1-t)W_p. For fixed a+b the leading mark a starts
    # at ceil((M-R)/2). All larger a have kappa=1, even when b<=0.
    left = middle = zero
    for R in range(p+1):
        a = (M-R+1)//2
        b = M-R-a
        first = x if a == b else g  # g*kappa
        geometric = t**a * ((1-t)*first + g*t)
        left += geometric * t**(2*R) * ratio(p, R) * (1-t**(a+b-(M-p-1)))
        middle += g*x**(M+1+3*R) * ratio(p, R) * (1-t**(p+1-R))
    U = sum((t**i * ratio(p, i) for i in range(p+1)), zero)
    assert left == middle == g*(1-t)*x**(M+1)*U, (p, M)


def check_unrestricted(top):
    """For A_n = sum of omega, compare W_n A_n with the cyclic count after (17)."""
    scaled = []
    for n in range(top+1):
        total = zero
        for parts in partitions(n, n):
            den = prod((W(m) for m in Counter(parts).values()), start=one)
            total += t**sum(i*a for i, a in enumerate(parts))*exact(W(n), den)
        scaled.append(total)
        cyclic = sum((x**j * ratio(n, j) * v for j, v in enumerate(scaled)), zero)
        assert total == cyclic == one, n


if __name__ == "__main__":
    check_unrestricted(18)
    print("Unrestricted partition sum and cyclic recurrence after (17): 19 identities, n=0..18")
    entries = sum(check_mass(n) for n in range(15))
    print("Auxiliary sum (15):", sum(n+2 for n in range(15)),
          "identities, n=0..14, r=-1..n,", entries, "partitions")
    stars = pairs = 0
    for p in range(3, 21):
        check_star(p)
        stars += 1
        for M in (2*p, 2*p+1):
            check_pair(p, M)
            pairs += 1
    print("One mark (20):", stars, "identities, p=3..20")
    print("Two marks (21):", pairs, "chains of equalities, M=2p or 2p+1")
    print("PASS integer polynomial comparisons with exact geometric tails")


def short_kernel(M, p, top):
    """Direct nullity in monomial symmetric coordinates vs (66)."""
    from flint import fmpz_mat
    L = M-p-1
    numer = zero
    for lam in partitions(M, L):
        exponent = sum(2*b+2*max(a+b-L, 0)
                       for j, b in enumerate(lam) for a in lam[:j])
        den = prod((W(m) for m in Counter(lam).values()), start=one)
        numer += x**exponent * exact(W(M), den) * (1-x)
    values = []
    for k in range(top+1):
        # Coefficient of numer/W(M).
        value = numer[k]-sum(W(M)[i]*values[k-i] for i in range(1, k+1))
        # Compute the translation derivative before imposing any block condition.
        source = [s for s in partitions(k, k) if len(s) <= M and
                  sum(i >= 2 for i in s) >= p+1]
        entries, rows = [], {}
        for j, lam in enumerate(source):
            for a in set(lam):
                beta = list(lam)
                beta.remove(a)
                if a > 1:
                    beta.append(a-1)
                key = tuple(sorted(beta, reverse=True))
                row = rows.setdefault(key, len(rows))
                coeff = a*beta.count(a-1) if a > 1 else M-len(beta)
                entries.append((row, j, coeff))
        mat = fmpz_mat(len(rows), len(source))
        for r, j, v in entries:
            mat[r, j] = v
        assert len(source)-mat.rank() == value, (M, p, k)
        values.append(value)
    first = next(i for i, a in enumerate(values) if a)
    print("Short kernel M p max_weight first_nonzero dimension_sum",
          M, p, top, first, sum(values))


if __name__ == "__main__":
    for params in ((6, 3, 27), (7, 3, 23), (8, 3, 21), (8, 4, 28), (9, 4, 25)):
        short_kernel(*params)
    print("PASS exact translation nullities vs (66)")
