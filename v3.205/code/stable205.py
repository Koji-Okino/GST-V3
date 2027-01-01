"""Stable sets and arithmetic bounds for q=(M-p-1)H-2M.

Standard library only. The cyclic transfer calculation does not use the
lattice determinant. No simultaneous quotient ranks are used or computed.
"""
from collections import Counter, defaultdict
from fractions import Fraction
from math import comb, gcd

from runpy import run_path
from pathlib import Path
run_path(str(Path(__file__).with_name("limit.py")))
if not __debug__:
    raise RuntimeError("Run without -O or -OO.")


def exact(a, b):
    q, rem = divmod(a, b)
    assert not rem, (a, b)
    return q


def cyclic(m, H, maximum):
    """Count rooted lists, retaining every total t<=maximum at once.

    There are H entries, each nonnegative, with cyclic adjacent sums
    <=m-1. Store polynomials in z as integers evaluated at 2**bits.
    No carry is possible: for lengths <=H and sums <=maximum,
    even the unrestricted counts are bounded by C(maximum+H,H).
    A shift by i digits appends i. A mask truncates after degree maximum.
    """
    bits = comb(maximum + H, H).bit_length()
    digit = (1 << bits) - 1
    mask = (1 << (bits * (maximum + 1))) - 1
    rooted = 0
    for first in range(m):
        # states[j] counts lists ending in j, with the fixed first entry.
        states = [0] * m
        states[first] = 1 << (bits * first)
        for _ in range(1, H):
            new = [0] * m
            prefix = 0
            for v in range(m - 1, -1, -1):
                prefix += states[m - 1 - v]
                new[v] = (prefix << (bits * v)) & mask
            states = new
        rooted += sum(states[:m-first])  # closing edge
    return [(rooted >> (bits * t)) & digit for t in range(maximum + 1)]


def c(a, b):
    assert a >= 0 and b > 0
    return Fraction(comb(a + b, a), a + b)


def lattice(M, H, p):
    m, D = M - p, (M - p) * H - M
    K = M // m
    assert D > M + H and K < H
    d = [1] + [(-1)**k * exact(D * comb(D - m*k - 1, k - 1), k)
               for k in range(1, K + 1)]
    u = [exact(D * comb(D + (m+1)*k, k), D + (m+1)*k)
         for k in range(K + 1)]
    for k in range(1, K + 1):
        assert sum(u[j] * d[k-j] for j in range(k + 1)) == 0

    C = [c(M - k*m, H - k) for k in range(K + 1)]
    F = [sum(d[j] * C[l+j] for j in range(K-l+1)) for l in range(K+1)]
    assert min(F) >= 0 and F[-1] > 0
    assert all(sum(u[j]*F[l+j] for j in range(K-l+1)) == C[l]
               for l in range(K+1))
    assert F[0].denominator == C[0].denominator == 1
    L, full = int(F[0]), int(C[0])
    delta0 = M * comb(H+p-2, p) - H * comb(H+p-2, p-1)
    assert D*C[1] == delta0
    correction = L - full + delta0
    factors = [D*u[j-1]-u[j] for j in range(2, K+1)]
    assert all(a > 0 for a in factors)
    assert correction == sum(a*F[j] for j, a in enumerate(factors, 2))
    assert correction >= 0 and (correction > 0) == (M <= 2*p)
    return L, full, correction


def sizes(M, H, p):
    def B(i):
        return 2*comb(H+i, i) + (M-i-1)*comb(H+i-1, i)
    return B(p), B(p-1) + comb(H+p-2, p)


def genus(M, H, q):
    # Count gaps by unweighted reachability below the conductor of <M,H>.
    F = (M - 1) * (H - 1)
    hit = bytearray(F)
    hit[0] = 1
    for step in (M, H, q):
        for t in range(step, F):
            hit[t] |= hit[t-step]
    return F - sum(hit)


BOUND = 360
EXTRA = {(3*k, 6*k+1, 3*k-3) for k in (5, 6, 10, 15)}
SHOW = {(4, 9, 1), (5, 11, 2), (6, 7, 2), (6, 13, 3), (6, 17, 3),
        (7, 10, 3), (8, 7, 3), (11, 5, 3), (17, 4, 3), (8, 9, 4),
        (13, 5, 4), (16, 5, 5), (9, 19, 6), (12, 25, 9)}


def main():
    triples = {(M, H, p)
               for M in range(4, BOUND//3 + 2)
               for H in range(4, BOUND//(M-1) + 2) if gcd(M, H) == 1
               for p in range(1, M-2) if (M-p-1)*H - 2*M > max(M, H)}
    assert SHOW <= triples and not EXTRA.intersection(triples)
    print("All admissible (M,H,p), p>=1, (M-1)(H-1)<=", BOUND, ":", len(triples))
    print("Extra triples:", sorted(EXTRA))
    groups = defaultdict(list)
    for M, H, p in triples | EXTRA:
        groups[M-p, H].append(M)
    distribution, shown, total = Counter(), [], 0
    for (m, H), Ms in sorted(groups.items()):
        lists = cyclic(m, H, max(Ms))
        for M in sorted(Ms):
            p, K = M - m, M // m
            q = (m-1)*H - 2*M
            assert p >= 1 and gcd(M, H) == 1 and q > max(M, H)
            L, full, correction = lattice(M, H, p)
            assert L == exact(lists[M], H)
            B, E = sizes(M, H, p)
            lower = B - E - full + L
            assert lower == 2*comb(H+p-2, p-1) + correction
            twice_g = 2 * genus(M, H, q)
            assert twice_g == (M-1)*(H-1) - 4*sum(j//(m-1) for j in range(M))
            distribution[K] += 1
            total += L
            if (M, H, p) in SHOW | EXTRA:
                shown.append((M, H, p, q, K, B, E, L, correction, lower, twice_g))

    print("M H p q K B E L correction Q1_lower_bound 2g")
    for row in sorted(shown):
        print(*row)
    print("Cases per K:", sorted(distribution.items()))
    print("Cases with p=3:", sum(p == 3 for M, H, p in triples | EXTRA))
    print("Cases with positive correction:", sum(distribution.values())-distribution[1])
    print("Triples, cyclic DP groups, stable classes:", sum(distribution.values()), len(groups), total)
    print("PASS cyclic DP, lattice count, inverse coefficients, positivity, binomial reduction, genus")


if __name__ == "__main__":
    main()
