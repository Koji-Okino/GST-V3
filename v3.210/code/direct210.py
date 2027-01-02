"""Rational cross-check of the difference profiles by full subset sums.

The test enumerates all 2**N choices, including the ordinary blocks.
Only the profile lists and the polynomial rows come from layers210.py.
The sample checks have no role in the proof of the symbolic identities.
"""
from fractions import Fraction as Q
from itertools import product
from math import factorial, gcd, prod
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError("Run without -O or -OO.")
layers = run_path(str(Path(__file__).resolve().with_name("layers210.py")))

# Independent encoding. Index one is a split and contributes a minus sign.
blocks = {'O': ((4,), (2, 2)), 'U': ((5,), (2, 3)),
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
    scale = fall(c-len(fixed), N+1) / ((-1)**N * factorial(N))
    scale *= fall(N, L)*(T-N+1)*fall(T, h)/fall(T, N)
    assert scale
    return sums, scale


def evaluate(poly, N, y, T):
    return sum((int(v)*N**int(a)*y**int(b)*T**int(d)
                for (a, b, d), v in poly.to_dict().items()), Q(0))


def admissible(p, H, M):
    return p >= 2 and gcd(M, H) == 1 and (M-p-1)*H-2*M > max(M, H)


def cases(r, label, h):
    if (r, label, h) in ((2, 6, 3), (3, 6, 4)):
        # Matched weights at H=6 would force even M. Test the identity
        # there on a separate grid, then use the same minor at H=7.
        yield 'grid', 4, 6, 11, 1
        yield 'minor', 4, 7, 10, 0
    else:
        for p in (4, 5):
            start = int(p == 5 and (r, label, h) != (3, 7, 3))
            for s in range(start, 10):
                M = 2*p+1+2*s+h-r
                if admissible(p, label, M):
                    yield 'matched', p, label, M, s
                    break
            else:
                raise AssertionError((r, label, h, p))
    if (r, label, h) in ((2, 7, 2), (3, 7, 3)):
        # The same minor applies at k=4N+h, independently of M.
        yield 'below', 4, 15, 7, 0
        yield 'boundary', 4, 9, 8, 0


def main():
    samples = entries = subsets = rows = 0
    print("r label h mode p H M s k size entries signed_subsets")
    assert len(layers['DATA']) == 13
    for r, label, h, words in layers['DATA']:
        for mode, p, H, M, s in cases(r, label, h):
            N = p+1
            c = Q(M, H)
            k = 4*N+2*s+h
            assert admissible(p, H, M)
            assert (k == M+2*p+3+r) == (mode in ('matched', 'minor'))
            signed, normalized, scales = [], [], []
            for word in words.split():
                values, scale = direct(word, N, s, h, c)
                actual = [evaluate(t, N, c-s, 2*c-s)
                          for t in layers['row'](word, label, h)]
                assert [scale*z for z in values] == actual, (p, H, M, word)
                signed.append(values)
                normalized.append(actual)
                scales.append(scale)
            det = determinant(signed)
            assert det and det*prod(scales) == determinant(normalized)
            n = len(signed)
            print(r, label, h, mode, p, H, M, s, k, n, 7*n, n*2**N)
            samples += 1
            rows += n
            entries += 7*n
            subsets += n*2**N
    print("Profiles", len(layers['DATA']), "nonzero determinants", samples,
          "rows", rows, "entries", entries, "signed subsets", subsets)


if __name__ == '__main__':
    main()
