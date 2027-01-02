"""Evaluate the untruncated upper bounds by a second partition enumeration.
The primary verification uses polynomial identities. These are exact
point evaluations, not polynomial proofs by interpolation.
"""
from collections import defaultdict
from math import comb, prod
from pathlib import Path
from runpy import run_path

run_path(str(Path(__file__).resolve().with_name("limit.py")))


def data(M, L):
    terms = defaultdict(int)
    counts = []

    def blocks(rem, least, cost):
        if rem == 0:
            terms[cost, tuple(sorted(r for a, r in counts))] += 1
            return
        for b in range(least, min(rem, L)+1):
            cross = sum(r*(a+max(a+b-L, 0)) for a, r in counts)
            same = b+max(2*b-L, 0)
            for m in range(1, rem//b+1):
                if 0 < rem-b*m <= b:
                    continue
                counts.append((b, m))
                blocks(rem-m*b, b+1, cost+2*(cross*m+same*comb(m, 2)))
                counts.pop()

    blocks(M, 1, 0)
    return terms


def check(p, M, x, terms):
    factorial = [1]
    for i in range(1, M+1):
        factorial.append(factorial[-1]*(1-x**i))
    scale = factorial[M]

    def quotient(den):
        q, rem = divmod(scale, den)
        assert rem == 0
        return q

    G = sum(n*x**w*quotient(prod(factorial[j] for j in key))
            for (w, key), n in terms.items())
    # Count exactly h threes. The remaining budget admits parts >=4.
    phi = sum(x**(3*h+4*i)*quotient(factorial[i])
              for h in range(2*p+2) for i in range(p-h//2+1))
    U = (1-x+x**(p+1))*quotient(factorial[p])
    lhs = ((1-x)*phi + (1-x)**2*(1-x**2)*(G-1) - x**(M+1)*(1-x**2)*U)
    rhs = 0
    if M == 2*p:
        J = [0] + list(range(2,p+1))
        square = sum(x**i for i in J)**2
        trace = sum(x**(2*i) for i in J)
        rhs = (1-x)*scale*x**(4*p+4)*((x+1)*square+(x-1)*trace)//2
    assert lhs == rhs, (p, M, x)


if __name__ == "__main__":
    total = 0
    for p in range(3, 21):
        for M in (2*p, 2*p+1):
            terms = data(M, M-p-1)
            count = sum(terms.values())
            for x in (2, -3, 5):
                check(p, M, x, terms)
            total += count
            print("p M partitions", p, M, count)
    assert total == 237926
    print("Exact evaluations", 108, "partitions", total)
