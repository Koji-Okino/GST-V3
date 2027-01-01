"""First differentiation at f-q=M+pH by exact rational residue ranks.

Use GST v3.184, (5)-(9), with the centered moments in GST v3.189,
Section 1. This shares the residue theorem and the multiplier series
(GST v3.189, Theorem 3). No assumed formula for E, G, Q1 or C is used
to compute the ranks. Coefficient lists start at zero and include final
zeroes. B, E, G run through R=M+pH, Q1 through R-1, C through F=f+1.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))

from collections import Counter
from functools import cache
from itertools import combinations
from math import comb, factorial, gcd, isqrt
import gc
from flint import fmpz_mat, nmod_mat

PRIME = 1000003
assert all(PRIME % d for d in range(2, isqrt(PRIME)+1))


def functional(M, H, r):
    """L_r with L_r(x^r) = r!, x = m_1 = -T. Unit parts are implicit."""
    @cache
    def raw(t):
        # L_r(x^(r-|t|) m_t). Apply (6) to x^(r-|t|+1) m_b.
        if not t:
            return factorial(r)
        j, b = t[0]-1, t[1:]

        def augmented(*a):
            return raw(tuple(sorted(b + tuple(i for i in a if i > 1))))

        z = (M*H + r - j*(M+H)) * augmented(j)
        z += M*H * sum(augmented(u, j-u) for u in range(1, j))
        z -= sum(i * raw(tuple(sorted(b[:k] + b[k+1:] + (i+j,))))
                 for k, i in enumerate(b))
        d = r - sum(t) + 1
        assert d > 0
        value, rem = divmod(z, d)
        # Along each path, divisors strictly increase and are at most r.
        assert not rem
        return value

    @cache
    def centered(y, b):
        # L_r(x^(r-|y|-|b|) y_y m_b), expanding one centered factor.
        if not y:
            return raw(b)
        j = y[0]
        return sum((-1)**(j-k) * comb(j, k) *
                   centered(y[1:], tuple(sorted(b + ((k,) if k >= 2 else ()))))
                   for k in range(j+1))

    return lambda a, b: centered(tuple(sorted(a+b)), ())


def gaussian(h, p):
    # The polynomial [h+p choose p]_x by the subset expansion.
    a = [0] * (h*p+1)
    for v in combinations(range(h+p), p):
        a[sum(v) - p*(p-1)//2] += 1
    return a


def multiplier(M, H, p):
    B = [0] * (M+p*H+1)
    for h, shifts in [(H, (0, M)), (H-1, range(p+1, M))]:
        for i, u in enumerate(gaussian(h, p)):
            for j in shifts:
                B[i+j] += u
    return B


def rank(rows):
    if not rows or not rows[0]:
        return 0
    rows = [[u//d for u in row] for row in rows for d in (gcd(*row) or 1,)]
    if len(rows) < len(rows[0]):
        rows = list(zip(*rows))
    return fmpz_mat(rows).rank()


def pairing(M, H, p):
    R = M + p*H
    e = min(M, H)
    assert p >= 1 and gcd(M, H) == 1 and M*H-M-H-R > max(M, H)
    L = {h: functional(M, H, R-h) for h in (0, M, H)}
    B = multiplier(M, H, p)
    assert B == B[::-1]

    @cache
    def mons(k, lo=2):
        if not k:
            return ((),)
        return tuple((i,) + t for i in range(lo, min(e, k)+1)
                     for t in mons(k-i, i))

    @cache
    def basis(k):
        # Labels omit the x-powers, which pad to k on one side and R-k
        # on the other. Inspect the square pairing of a subset. We need
        # only reach B[k], a known upper bound at both complementary weights.
        if 2*k > R:
            return basis(R-k)
        candidates = (basis(k-1) if k else ()) + mons(k)
        mat = nmod_mat([[L[0](a, b) % PRIME for b in candidates]
                        for a in candidates], PRIME)
        reduced, r = mat.rref()
        assert r == B[k], (M, H, p, k, r, B[k])
        pivots = [next(j for j in range(len(candidates)) if reduced[i, j])
                  for i in range(r)]
        # Directly certify the chosen labels on BOTH sides.
        assert nmod_mat([[mat[i, j] for j in pivots] for i in pivots], PRIME).rank() == r
        return tuple(candidates[i] for i in pivots)

    G, E = [], []
    for k in range(R+1):
        # The exact-weight monomials have no x factor.
        G.append(rank([[L[0](a, u) for u in mons(k)] for a in basis(R-k)]))
        # I(q) is contained in I(q+h). Both arguments factor through B.
        E.append(rank([[L[h](a, u) for u in basis(k)]
                       for h in (M, H) if k+h <= R for a in basis(R-h-k)]))
    Q = [b-g-t for b, g, t in zip(B[1:], G[1:], E)]
    assert B[0] == G[0] == 1 and E[-1] == 0 and min(Q) >= 0
    return B, E, G, Q


def simultaneous(M, H, G):
    F = (M-1)*(H-1)
    A = [1] + [0]*F
    for j in range(1, M):
        for i in range(j+1, F+1):
            A[i] += A[i-j-1]
        for i in range(F, H+j-1, -1):
            A[i] -= A[i-H-j]
    assert A == A[::-1] and (M+H)*sum(A) == comb(M+H, M)
    for i, u in enumerate(G):
        A[i] -= u
    C = A[::-1]
    assert min(C) >= 0
    return C


def verify(M, H, p):
    B, E, G, Q = pairing(M, H, p)
    C = simultaneous(M, H, G)
    q = M*H - 2*M - (p+1)*H
    predicted = multiplier(M, H, p-1) + [0]*H
    for i, u in enumerate(gaussian(H-2, p)):
        predicted[i+2*p] += u
    assert predicted == E

    # The selected cases have M >= 2p. This tests the conjectural
    # equality after the rank calculation, including the double-start term.
    assert M >= 2*p
    twice = (H-4)*p*p-p if M == 2*p else 0
    assert twice % 2 == 0
    correction = twice//2
    assert sum(Q) == 2*comb(H+p-2, p-1) + correction
    full = comb(M+H, M)//(M+H)
    delta = M*comb(H+p-2, p) - H*comb(H+p-2, p-1) - correction
    assert sum(C) == full-delta
    top = max(i for i, c in enumerate(C) if c)
    assert top == (M-1)*(H-1)-4*sum(i//(M-p-1) for i in range(M))
    assert C[top] == 1
    print("M H p q dimB dimE dimG dimQ1 dimC topC correction",
          M, H, p, q, sum(B), sum(E), sum(G), sum(Q), sum(C), top, correction)
    for tag, vector in zip(("B", "E", "G", "Q1", "C"), (B, E, G, Q, C)):
        print(tag, *vector)
    return Q, len(C)


BOUND = 37
EXTRA = [(6, 13, 3), (7, 13, 3), (6, 17, 3), (8, 9, 4),
         (10, 9, 4), (16, 5, 5), (18, 5, 6)]


def main():
    grid = [(M, H, p) for p in range(3, BOUND+1)
            for M in range(1, BOUND+1)
            for H in range(1, (BOUND-M)//p+1)
            if gcd(M, H) == 1 and M*H-2*M-(p+1)*H > max(M, H)]
    cases = grid + EXTRA
    assert len(set(cases)) == len(cases)
    print("Full grid p>=3, M+pH <=", BOUND, len(grid), "cases")
    print("Extra cases", EXTRA)
    q1, n = {}, 0
    for case in cases:
        q1[case], size = verify(*case)
        n += size
        gc.collect()
    a, b = q1[6, 13, 3], q1[7, 13, 3]
    assert (sum(a), sum(b)) == (221, 182)
    assert a[:16] == b[:16] and (a[16], b[16]) == (13, 12)
    print("Cases by p", sorted(Counter(p for M, H, p in cases).items()))
    w = sum(map(len, q1.values()))
    print("Triples, B/E/G weights each, Q1 weights, C weights", len(cases), w+len(cases), w, n)
    print("PASS exact residue ranks, E series, Q1 dimensions, C dimensions and leading terms")


if __name__ == "__main__":
    main()
