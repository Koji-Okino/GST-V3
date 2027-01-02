"""Check the low-weight table by counting omitted partitions.

The first pass uses only integer partition counts. The second computes
W-A-xD from Gaussian polynomials. The last compares both with the full
series from the nine simultaneous quotients. No quotient code is imported.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))

from collections import Counter
from functools import cache
from math import gcd
from flint import fmpz_poly as Poly

X = Poly([0, 1])


@cache
def partitions(w, lo, hi, slots):
    """Partitions of w into at most slots parts in [lo,hi]."""
    if w == 0:
        return 1
    if hi < lo or w < lo or slots == 0 or w > slots * hi:
        return 0
    if hi > w:
        return partitions(w, lo, w, slots)
    return (partitions(w, lo, hi-1, slots)
            + partitions(w-hi, lo, hi, slots-1))


def omitted(w, p, H):
    # Length l > p. Remove two from each part and keep the positive
    # increments, whose sum need only be at most w-2*l.
    return sum(partitions(s, 1, H-2, l)
               for l in range(p+1, w//2+1)
               for s in range(w-2*l+1))


def codimension(k, p, H):
    # Count t=floor(d_3/2)+sum_{i>=4}d_i >= p+1.
    # The b pairs of threes have cost 6 each. The other t-b parts cost
    # 4 plus increments. What remains must be 2a+3e with e in {0,1}.
    count = 0
    for t in range(p+1, k//4+1):
        for b in range(min(t, (k-4*t)//2)+1):
            left = k-4*t-2*b
            for s in range(left+1):
                if left-s != 1:
                    count += partitions(s, 1, H-4, t-b)
    return count


def pieces(k, p, H, M):
    # No triple from the numerator through this cutoff for d=0,1,2,3.
    assert k < 3*M+6 and k <= 4*p+7
    a = omitted(k-M-1, p, H)
    b = omitted(k-M-H, p-1, H)
    w = k-2*M
    c = sum(partitions(w-i-j, 2, H, w//2)
            for i in range(1, min(H, w))
            for j in range(i+1, min(H, w-i+1)))
    return a, b, c, codimension(k, p, H)


def prediction(p, H, M):
    start, stop = 2*M+3, 4*p+8
    return tuple(a-b-c-z for a, b, c, z in
                 (pieces(k, p, H, M) for k in range(start, stop)))


def expected(d, H):
    if d == 0:
        return (0, 0, 1, 1, 3-int(H == 7))
    if d == 1:
        return (-1, 0, -1, 0, 0, 2, 3)
    assert d == 2 and H % 2 == 1
    if H == 7:
        return (-1, -1, -2, -2, -3, -2, -2, 0, 2)
    return (-1, -1, -2, -2, -3, -3, -3, -2+int(H == 9), int(H == 9))


def admissible(p, H, M):
    return (p >= 2 and gcd(M, H) == 1 and
            (M-p-1)*H-2*M > max(M, H))


def representatives():
    # Largest offsets in the pair sum, increments and shifted omission
    # are respectively 7+2d, d+4 and 7+d-H. Codimension uses H only
    # through 7. At H >= max(7+2d, d+8) all four counts stabilize.
    # Odd H is forced for even M. For p >= d+3 the length restrictions
    # on increments do not affect any of these counts.
    print("Representative rows in k=2M+3,...,4p+7")
    for d in range(3):
        end = max(7+2*d, d+8)
        heights = [h for h in range(7, end+2) if d % 2 or h % 2]
        heights = [h for h in heights if h < end] + [min(h for h in heights if h >= end)]
        for H in heights:
            p = next(p for p in range(d+3, 30) if admissible(p, H, 2*p-d))
            M = 2*p-d
            row = prediction(p, H, M)
            assert row == expected(d, H)
            print("d H p M", d, H, p, M, "row", *row)


@cache
def gaussian(h, r):
    if not h or not r:
        return X**0
    return gaussian(h-1, r) + X**h * gaussian(h, r-1)


@cache
def centered(H, M):
    A, rem = divmod((1-X)*gaussian(H, M), 1-X**(H+M))
    assert not rem
    return A


@cache
def target(p, H):
    return (X**(2*p+2)+X**(2*p+4))*sum(
        X**(4*j)*gaussian(H-2, p-1-j) for j in range(p))


def direct(p, H, M):
    def B(r):
        return ((1+X**M)*gaussian(H, r) +
                sum(X**i for i in range(r+1, M))*gaussian(H-1, r))
    W = B(p) - X*(B(p-1) + X**(2*p)*gaussian(H-2, p))
    return W - centered(H, M) - X*target(p, H)


def crosscheck():
    counts = Counter()
    total = 0
    for p in range(3, 21):
        for H in range(7, 31):
            for d in range(min(p-3, 3)+1):
                M = 2*p-d
                if not admissible(p, H, M):
                    continue
                row = prediction(p, H, M)
                if d <= 2:
                    assert row == expected(d, H)
                assert (X**(2*M+3)*Poly(list(row)) ==
                        direct(p, H, M).truncate(4*p+8))
                if d:
                    assert row[0] == -1
                counts[d] += 1
                total += 4*p+8
    print("Direct W-A-xD, 3<=p<=20, 7<=H<=30, 0<=d<=3")
    print("By deficit", sorted(counts.items()), "triples", sum(counts.values()),
          "coefficients", total)


def logs():
    path = Path(__file__).resolve().parents[1] / "results/small210.log"
    lines = path.read_text(encoding="ascii").splitlines()
    assert len(lines) == 37
    seen = set()
    total = 0
    for i in range(0, 36, 4):
        p, H, M, q = map(int, lines[i].split()[12:16])
        assert admissible(p, H, M) and q == (M-p-1)*H-2*M
        d = 2*p-M
        assert 1 <= d <= 3
        seen.add((p, H, M))
        assert lines[i+3].startswith("Q-D ")
        diff = Poly(list(map(int, lines[i+3].split()[1:])))
        low = (X*diff).truncate(4*p+8)
        assert low == X**(2*M+3)*Poly(list(prediction(p, H, M)))
        assert low == direct(p, H, M).truncate(4*p+8)
        assert not diff.truncate(2*M+2) and diff[2*M+2] == -1
        top = 6*p+(d+1)*(H-3)
        assert top == (M-1)*(H-1)-2*q-4
        assert diff.degree() == top and diff[top] == 1
        total += 4*p+8
        print("p H M first_negative top top_coefficient", p, H, M,
              2*M+2, top, diff[top])
    assert len(seen) == 9
    print("Simultaneous quotient triples", len(seen),
          "coefficients of x(Q-D) through 4p+7", total)


if __name__ == "__main__":
    representatives()
    crosscheck()
    logs()
