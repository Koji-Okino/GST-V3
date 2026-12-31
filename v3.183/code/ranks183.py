"""Supplementary rational ranks in the original, unspecialized variables."""

from pathlib import Path
from runpy import run_path

run_path(str(Path(__file__).resolve().with_name("limit.py")))
from functools import cache
from math import gcd
from flint import fmpq, fmpq_mat


# Sorted tuples represent monomials in x_2,...,x_e.
@cache
def part(e, n, lo=2):
    if n == 0:
        return [()]
    return [(k,) + v for k in range(lo, min(e, n) + 1) for v in part(e, n - k, k)]


@cache
def power(e, q, n):
    # Coefficient of v^n in (1 + sum x_k v^k)^(q/e), by differentiation.
    if n == 0:
        return {(): fmpq(1)}
    p = {}
    for j in range(2, min(n, e) + 1):
        s = fmpq((e + q) * j - e * n, e * n)
        for v, c in power(e, q, n - j).items():
            w = tuple(sorted(v + (j,)))
            p[w] = p.get(w, 0) + s * c
    return {w: c for w, c in p.items() if c}


# For g=T^k+... solve one linear system across the tested weights.
# At weight q+i put the ideal columns first. The echelon rows with
# zero entries in all those columns are the constraints on g alone.
def rows(e, m, q, i, k):
    n = q + i
    mons = part(e, n)

    def shifted(row, mul):
        d = {tuple(sorted(t + mul)): v for t, v in row.items()}
        return [d.get(t, 0) for t in mons]

    cols = [shifted(power(e, m, m + j), w) for j in range(1, e) for w in part(e, n - m - j)]
    nr = len(cols)
    cols.extend(shifted(power(e, q, n - j), (j,)) for j in range(2, k + 1))
    cols.append(shifted(power(e, q, n), ()))
    reduced, rank = fmpq_mat(cols).transpose().rref()
    for j in range(rank):
        if all(not reduced[j, t] for t in range(nr)):
            yield [reduced[j, t] for t in range(nr, nr + k)]


def first(e, m, q, limit):
    for k in range(1, 4):
        checks = []
        for i in range(k + 1, limit + 1):
            checks.extend(rows(e, m, q, i, k))
            if not checks:
                continue
            if (
                k == 1
                or fmpq_mat([r[:-1] for r in checks]).rank() < fmpq_mat(checks).rank()
            ):
                break
        else:
            return k
    return 4


def predicted(e, m, q):
    if gcd(e, m) > 1:
        return 3 if e == 4 and q == m - 4 else 4
    r = e * m - e - m - q
    return 1 if r == 0 else 2 if r in (e, m) else 3 if r in (2 * e, 2 * m) else 4


from collections import Counter

path = Path(__file__).resolve().parents[1] / "results" / "fourth183.log"
subset = []
for line in path.read_text("ascii").splitlines():
    if not line[0].isdigit():
        continue
    a, b, c, v = line.split()
    e, m, q = map(int, [a, b, c])
    assert first(e, m, q, 9) == predicted(e, m, q) == (4 if v == ">3" else int(v))
    subset.append((e, m, q))
assert len(set(subset)) == 14
print("14/14 simultaneous systems through index 9 reproduced by differentiated expansion.")
counts = Counter()
for e in range(4, 9):
    for m in range(e + 1, 13):
        if m % e == 0:
            continue
        for q in range(1, 15):
            if any((q - i * m) % e == 0 for i in range(1 + q // m)):
                continue
            value = first(e, m, q, 8)
            assert value == predicted(e, m, q), (e, m, q, value)
            counts[value] += 1
print("Positive gaps, 4 <= e <= 8, e < m <= 12, e does not divide m, q <= 14, index <= 8")
print("Total", sum(counts.values()), "k=1,2,3 or >3:", *(counts[i] for i in (1, 2, 3, 4)))
