"""Exact polynomial identities for the two-cluster vanishing bound.

No cutoff in series weight.  The two sums are multiplied throughout by
(1-x)(1-x^2)(x)_M.  Each division over Z[x] must have zero remainder.
"""
from collections import Counter
from functools import cache
from math import prod
from pathlib import Path
from runpy import run_path
from flint import fmpz_poly

run_path(str(Path(__file__).with_name("limit.py").resolve()))
x = fmpz_poly([0, 1])
one = x**0
last = 20


@cache
def factorial(n):
    if not n:
        return one
    return factorial(n-1)*(1-x**n)


def exact(a, b):
    q, r = divmod(a, b)
    assert not r and b
    return q


def partitions(n, top):
    if not n:
        yield ()
        return
    for a in range(1, min(n, top)+1):
        for rest in partitions(n-a, a):
            yield (a,)+rest


def gordon(M, L):
    # Collect equal denominators first. q is a decreasing partition.
    groups = {}
    count = 0
    for q in partitions(M, L):
        total = sum(i*b for i, b in enumerate(q))
        for i, b in enumerate(q):
            for a in q[:i]:
                if a+b <= L:
                    break
                total += a+b-L
        den = tuple(sorted(Counter(q).values()))
        groups.setdefault(den, Counter())[2*total] += 1
        count += 1
    ans = fmpz_poly([])
    for multiplicities, terms in groups.items():
        numer = fmpz_poly([terms[i] for i in range(max(terms)+1)])
        den = prod((factorial(m) for m in multiplicities), start=one)
        ans += numer*exact(factorial(M), den)
    # (x)_M times the uncentered partition sum
    return ans, count


def check(p, M):
    L = M-p-1
    G, count = gordon(M, L)
    F = factorial(M)
    scale = (1-x)*(1-x**2)*F
    # The unrestricted count: arbitrary padding by twos and at most one
    # extra three, plus pairs of threes and parts at least four.
    Phi = (1+x**3)*(1-x)*sum(
        x**(4*i)*sum(x**(6*j) for j in range(p-i+1))*exact(F, factorial(i))
        for i in range(p+1))
    R = sum(x**(2*i)*exact(F, factorial(i)) for i in range(p+1))
    assert R == (1-x+x**(p+1))*exact(F, factorial(p))
    upper = Phi + (1-x)*(1-x**2)*((1-x)*G-(1-x))
    upper -= x**(M+1)*(1-x**2)*R
    expected = fmpz_poly([])
    if M == 2*p:
        J = [0, *range(2, p+1)]
        sym = sum(x**(i+j) for i in J for j in J if i <= j)
        alt = sum(x**(i+j) for i in J for j in J if i < j)
        expected = exact(scale, 1-x**2)*x**(4*p+4)*(x*sym+alt)
    assert upper == expected
    print("p M L partitions scaled_G_degree", p, M, L, count, G.degree())
    return count


if __name__ == "__main__":
    total = sum(check(p, M) for p in range(3, last+1) for M in (2*p, 2*p+1))
    print("Polynomial identities", 2*(last-2), "partitions", total)
