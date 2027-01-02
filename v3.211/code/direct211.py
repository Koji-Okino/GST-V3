"""Rational cross-check of the difference profiles by full subset sums.

The test enumerates all 2**N choices, including the ordinary blocks.
Only the profile lists and the polynomial rows come from minors211.py.
The sample checks have no role in the proof of the symbolic identities.
"""
from fractions import Fraction as Q
from itertools import product
from math import factorial, gcd, prod
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError("Run without -O or -OO.")
layers = run_path(str(Path(__file__).resolve().with_name("minors211.py")))

# Independent encoding. Index one is a split and contributes a minus sign.
blocks = {'D': ((3, 3), (2, 2, 2)), 'O': ((4,), (2, 2)), 'U': ((5,), (2, 3)),
          'V': ((6,), (3, 3)), 'W': ((6,), (2, 4)), 'X': ((7,), (2, 5))}


def fall(x, n):
    assert n >= 0
    return prod(x-i for i in range(n))


def determinant(A):
    """Ordinary Gaussian elimination over the rationals."""
    B = [line[:len(A)] for line in A]
    z = Q(1)
    for i in range(len(A)):
        j = next(j for j in range(i, len(A)) if B[j][i])
        if i != j:
            B[i], B[j] = B[j], B[i]
            z = -z
        z *= B[i][i]
        for j in range(i+1, len(A)):
            scale = B[j][i] / B[i][i]
            B[j] = [x-scale*y for x, y in zip(B[j], B[i])]
    return z


def direct(word, N, s, h, c):
    fixed = [2]*s + [int(x) for x in word if x.isdigit()]
    special = [blocks[x] for x in word if x.isalpha()]
    L = len(special)
    assert L <= N
    choices = special + [blocks['O']]*(N-L)
    sums = [Q(0) for _ in range(7)]
    for bits in product((0, 1), repeat=N):
        parts = fixed.copy()
        for pair, bit in zip(choices, bits):
            parts.extend(pair[bit])
        assert sum(parts) == 4*N + 2*s + h
        d2, d3, d4, d5 = (parts.count(i) for i in range(2, 6))
        f0, f1, f2, f3 = (fall(d2, N-j) for j in range(4))
        numerators = (f0, f1*d3, f2*d3*(d3-1), f1*d4,
                      f3*d3*(d3-1)*(d3-2), f2*d3*d4, f1*d5)
        sign_over_delta = (-1)**sum(bits) / (c+N-len(parts))
        for j, value in enumerate(numerators):
            sums[j] += sign_over_delta*value
    # Invert the partial-fraction scalar and apply the row normalization.
    T = 2*c-s
    scale = fall(c-len(fixed)-word.count("D"), N+1) / ((-1)**N * factorial(N))
    scale *= fall(N, L)*(T-N+1)*fall(T, h)/fall(T, N)
    assert scale
    return sums, scale


def evaluate(poly, N, y):
    return sum((int(v)*N**int(a)*y**int(b)
                for (a, b), v in poly.to_dict().items()), Q(0))


def main():
    samples = entries = subsets = rows = 0
    print("t lower_H u H M N size signed_subsets")
    assert len(layers["DATA"]) == 12
    for t,H0,u,cols,words in layers["DATA"]:
        cases = []
        for N in range(3,15):
            M = 2*N+u-t-1
            H = H0
            if gcd(M,H)!=1 or (M-3)*H-2*M<=max(M,H):
                continue
            assert M>4 and 4*N+u-M-1-2*N==t
            cases.append((H,M,N))
            if len(cases)==3:
                break
        assert len(cases)==3,(t,H0,u,cases)
        for H,M,N in cases:
            c = Q(M,H)
            A = []
            for key in words.split():
                vals,scale = direct(key,N,0,u,c)
                direct_row = [v*scale for v in vals]
                assert direct_row == [evaluate(f,N,c) for f in layers["row"](key,H0,u)]
                A.append([direct_row[i] for i in map(int,cols)])
                entries += 7
                rows += 1
            assert determinant(A)
            samples += 1
            subsets += len(A)*2**N
            print(t,H0,u,H,M,N,len(A),len(A)*2**N)
    print("Minors, rows, entries, subsets",samples,rows,entries,subsets)


if __name__ == "__main__":
    main()
