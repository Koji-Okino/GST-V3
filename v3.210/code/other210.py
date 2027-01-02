"""Second modular check and gap-poset count for the nine finite examples.

Only the quotient routine and its differential equations are shared with
small210.py. For the second pass we change both the prime and the variable
order. We enumerate rectangle partitions and use Python integers to recover
the three full coefficient lists. Stable sets are counted as upper sets of
the gaps ordered by differences in the semigroup.
"""
from functools import cache
from itertools import combinations_with_replacement
from math import gcd, isqrt
from pathlib import Path
from runpy import run_path

BASE = Path(__file__).resolve().parents[1]
simultaneous = run_path(str(BASE / "code/small210.py"))["simultaneous"]
PRIME = 32003
assert all(PRIME % n for n in range(2, isqrt(PRIME) + 1))


def gap_count(M, H, q):
    # The conductor of <M,H> bounds that of <M,H,q>.
    F = (M - 1) * (H - 1)
    inside = [True] + [False] * (F - 1)
    for i in range(1, F):
        inside[i] = any(i >= j and inside[i-j] for j in (M, H, q))
    gaps = [i for i in range(F) if not inside[i]]
    lower = [sum(1 << i for i, b in enumerate(gaps)
                 if b <= a and inside[a-b]) for a in gaps]
    upper = [sum(1 << i for i, b in enumerate(gaps)
                 if b >= a and inside[b-a]) for a in gaps]

    @cache
    def count(mask):
        if not mask:
            return 1
        # Include this point and all larger points, or exclude it and
        # all smaller points. The pivot only affects the running time.
        i = max((j for j in range(len(gaps)) if (mask >> j) & 1),
                key=lambda j: ((lower[j] & mask).bit_count()
                               * (upper[j] & mask).bit_count()))
        return count(mask & ~upper[i]) + count(mask & ~lower[i])

    return len(gaps), count((1 << len(gaps)) - 1)


@cache
def rectangle(h, r):
    # Weakly increasing tuples, with zeros allowed, give each partition once.
    a = [0] * (h*r + 1)
    for t in combinations_with_replacement(range(h + 1), r):
        a[sum(t)] += 1
    return tuple(a)


def at(a, i):
    return a[i] if 0 <= i < len(a) else 0


def trimmed(a):
    while a and a[-1] == 0:
        a.pop()
    return a


def recover(p, H, M, C):
    F = (M - 1) * (H - 1)
    # Division by 1-x^(M+H), using the coefficient recursion.
    A = []
    R = rectangle(H, M)
    for i in range(len(R) + 1):
        A.append(at(R, i) - at(R, i-1) + at(A, i-M-H))
    assert len(trimmed(A)) == F + 1

    def B(r, i):
        s = rectangle(H, r)
        t = rectangle(H - 1, r)
        return (at(s, i) + at(s, i-M) +
                sum(at(t, i-j) for j in range(r+1, M)))

    def E(i):
        return B(p-1, i) + at(rectangle(H-2, p), i-2*p)

    def D(i):
        return sum(at(rectangle(H-2, p-1-j), i-b-4*j)
                   for b in (2*p+2, 2*p+4) for j in range(p))

    assert M + p*H < F and max(6*p, (p-1)*H + 6) < F
    assert len(C) <= F + 1
    Q, diff = [], []
    for k in range(F + 1):
        xQ = B(p, k) - E(k-1) - A[k] + at(C, F-k)
        assert xQ >= 0
        if k == 0:
            assert xQ == 0
        else:
            Q.append(xQ)
            diff.append(xQ - D(k-1))
    return trimmed(Q), trimmed(diff)


def main():
    cases = [(4, 15, 7), (4, 16, 7), (5, 10, 9), (5, 11, 9),
             (6, 9, 11), (6, 11, 10), (7, 8, 13), (8, 9, 14), (8, 10, 13)]
    lines = (BASE / "results/small210.log").read_text(encoding="ascii").splitlines()
    assert len(lines) == 4*len(cases) + 1
    total, entries = 0, [0, 0, 0]
    print("Modulus", PRIME, "reversed variable order")
    print("p H M q gaps count C_entries Q_entries diff_entries")
    header = "p H M q L dimQ topQ sumDiff firstNeg lastNeg firstPos coeffPos"
    for i, (p, H, M) in enumerate(cases):
        q = (M-p-1)*H - 2*M
        assert gcd(M, H) == 1 and M < 2*p and q > max(M, H)
        gaps, L = gap_count(M, H, q)
        C = simultaneous((M, H, q), P=PRIME, reverse=True)
        assert sum(C) == L
        Q, diff = recover(p, H, M, C)
        neg = [j for j, v in enumerate(diff) if v < 0]
        pos = [j for j, v in enumerate(diff) if v > 0]
        meta = [p, H, M, q, L, sum(Q), len(Q)-1, sum(diff),
                neg[0], neg[-1], pos[0], diff[pos[0]]]
        assert lines[4*i] == header + " " + " ".join(map(str, meta))
        for j, (label, row) in enumerate((("C", C), ("Q", Q), ("Q-D", diff))):
            assert lines[4*i+1+j] == label + " " + " ".join(map(str, row))
            entries[j] += len(row)
        total += L
        print(p, H, M, q, gaps, L, len(C), len(Q), len(diff), flush=True)
    assert lines[-1] == ("Triples, stable sets, coefficients through 4p+3 "
                        + f"{len(cases)} {total} {sum(4*p+4 for p, H, M in cases)}")
    print("Full lists agree", *entries, "coefficients", sum(entries),
          "stable sets", total)


if __name__ == "__main__":
    main()
