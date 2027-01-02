"""Generate differences of first derivatives by two position changes.
Verify lower bounds over a prime field. Matrices are coefficient tables
in S and V, with a missing power of the separation restored by weight.
"""
from math import factorial, isqrt
import os
from pathlib import Path
from runpy import run_path

run_path(str(Path(__file__).resolve().with_name("limit.py")))
os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
import numpy as np

P = 65521
assert all(P % i for i in range(2, isqrt(P)+1))
# Reduced coefficients are below P. Each convolution adds at most
# 21^2 products before reduction. Each differentiation weight is below 128.
assert 21**2 * P**2 < 2**62 and 128*P < 2**62


def run(p):
    n, e = p+1, 4*p+5
    J = [0, *range(2, n)]

    def expected(j):
        # At k=e+j the diagonal needs 2i<=j and j even.
        # Off the diagonal the two series terms alternate.
        return sum(i+l <= j+1 and (i < l or (i == l and j % 2 == 0))
                   for i in J for l in J)

    def mul(x, y):
        out = np.zeros_like(x)
        for i, j in zip(*np.nonzero(y)):
            out[i:, j:] += x[:n-i, :n-j]*int(y[i, j])
        return out % P

    def power(x, k):
        z = one
        for _ in range(k):
            z = mul(z, x)
        return z

    one = np.zeros((n, n), dtype=np.int64)
    one[0, 0] = 1
    S = np.roll(one, 1, axis=0)
    V = S.T

    def block(a, b):
        return one+a*(S+V)+b*mul(S, V)

    seed = mul(block(9, 72), power(block(4, 12), p-1))
    for i, j in np.ndindex(n, n):
        seed[i, j] = (int(seed[i, j])*p**(i+j)*factorial(p-i)
                      * factorial(p-j)*(-1)**j) % P
    y = one-S-V
    z = -one-S-V
    f2 = (power(y, 2)+power(z, 2)+4*(mul(y, S)+mul(z, V))) % P
    operators = []
    for m in (1, 2):
        diff = (power(y, m+1)-power(z, m+1)) % P
        operators.append((diff, (m+1)*2*power(y, m) % P, (m+1)*2*power(z, m) % P))
    i, j = np.indices((n, n))

    def act(w, x, m):
        d, a, b = operators[m-1]
        return (mul(x*(w-i-j) % P, d)+mul(x*i % P, a)+mul(x*j % P, b)) % P

    bases = []
    for h in range(2*p+1):
        pivots = {}

        def insert(x):
            for key, vec in pivots.items():
                if x[key]:
                    x = (x-int(x[key])*vec) % P
            if x.any():
                key = tuple(np.argwhere(x)[0])
                pivots[key] = x*pow(int(x[key]), -1, P) % P

        if h == 0:
            insert(seed)
        if h >= 1:
            for x in bases[-1]:
                insert(act(e+h-1, x, 1))
        if h >= 2:
            for x in bases[-2]:
                insert(act(e+h-2, x, 2))
                insert(mul(x, f2))
        bases.append(list(pivots.values()))
        assert len(pivots) == expected(h), (p, h, len(pivots), expected(h))
    ranks = list(map(len, bases))
    print("p", p, "ranks", *ranks)
    return len(ranks), sum(ranks)


if __name__ == "__main__":
    print("Modulus", P)
    cases, pivots = zip(*(run(p) for p in range(3, 21)))
    print("Weights", sum(cases), "pivots", sum(pivots))
