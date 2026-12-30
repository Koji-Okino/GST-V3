"""Extra exact checks in the full or projected ring, and for (46).
Use only Python integers and fractions. No FLINT matrix routines.
"""
from collections import Counter
from fractions import Fraction
from functools import lru_cache
from math import factorial, gcd, prod, lcm
from pathlib import Path
from runpy import run_path

root = Path(__file__).resolve().parents[1]
run_path(str(root / "code" / "limit.py"))


def add(basis, vector):
    """Sparse integer row reduction over Q, removing content at each pivot."""
    while vector:
        col = min(vector)
        if col not in basis:
            basis[col] = vector
            return True
        pivot = basis[col]
        a, b = pivot[col], vector[col]
        common = gcd(a, b)
        a, b = a // common, b // common
        v = {j: a * x for j, x in vector.items()}
        for j, x in pivot.items():
            v[j] = v.get(j, 0) - b * x
        g = gcd(*v.values()) or 1
        vector = {j: x // g for j, x in v.items() if x}
    return False


def rank_test(e, m, q, low, limit):
    # A monomial is the decreasing list of its indices. Build each row
    # from a multiplier and the ordinary binomial expansion of W^(u/e).
    @lru_cache(None)
    def terms(w, top, length):
        if w == 0:
            return ((),)
        if not (low <= w <= top * length):
            return ()
        return tuple((j,) + tail for j in range(min(w, top), low - 1, -1)
                     for tail in terms(w - j, j, length - 1))

    n = q + 6
    cols = {v: j for j, v in enumerate(terms(n, e, limit))}
    rows = []
    for u, last in [(m, e - 1), (q, 6)]:
        for t in range(1, min(last, n - u) + 1):
            for gamma in terms(n - u - t, e, limit):
                length = limit - len(gamma)
                row = {}
                for beta in terms(u + t, e, length):
                    size = len(beta)
                    # Clear all denominators by e^length * length! per row.
                    num = prod(u - j * e for j in range(size))
                    den = prod(factorial(v) for v in Counter(beta).values())
                    assert factorial(length) % den == 0
                    idx = cols[tuple(sorted(gamma + beta, reverse=True))]
                    row[idx] = num * e**(length - size) * (factorial(length) // den)
                if u == q and t == 6:
                    target = row
                elif row:
                    rows.append(row)
    basis = {}
    for row in sorted(rows, key=len):
        add(basis, row)
    before = len(basis)
    assert add(basis, target), (e, m, q)
    terms.cache_clear()
    return len(cols), len(rows), before, len(basis)


def tables():
    projections = (root / "data/projections192.tsv").read_text("ascii").splitlines()[1:]
    for line in projections:
        e, m, q, length, low, dim, rows, rank = map(int, line.split())
        assert rank_test(e, m, q, low, length) == (dim, rows, rank, rank + 1)
    assert len(projections) == 192
    print("Direct binomial expansion and sparse elimination: 192 projected ranks agree.")
    full = (root / "results/small192.log").read_text("ascii").splitlines()[1:-1]
    assert [s.split()[:3] for s in full] == [s.split()[:3] for s in projections
                                            if int(s.split()[2]) <= 22]
    for line in full:
        e, m, q, h, dim, before, after = map(int, line.split())
        assert h == 6 and after == before + 1
        width, _, r0, r1 = rank_test(e, m, q, 2, (q + h) // 2)
        assert (width, r0, r1) == (dim, before, after)
    assert len(full) == 68
    print("Direct binomial expansion and sparse elimination: 68 full ranks agree.")


def kernels():
    # Test (46) in the original pair coordinates, with one outer pair.
    # The map here has p+2 columns (all monomials of degree <= p+1).
    count = 0
    for p in range(1, 10):
        for eps in (0, 1):
            for c in (Fraction(3, 7), Fraction(8, 3), Fraction(19, 5)):
                def g(x):
                    t = x - p
                    return (1 if eps else t) * prod(c + 1 - x + j for j in range(p + eps))
                weights = [Fraction(1)]
                for x in range(2 * p + eps):
                    weights.append(weights[-1] * (x + c - p + 1) / (x - c))
                basis = {}
                for x in range(p + 1):
                    y = 2 * p + eps - x
                    assert weights[x] * g(x) + weights[y] * g(y) == 0
                    v = [weights[x] * x**j + weights[y] * y**j for j in range(p + 2)]
                    den = lcm(*(a.denominator for a in v))
                    assert add(basis, {j: int(den * a) for j, a in enumerate(v) if a})
                assert len(basis) == p + 1 and g(2 * p + eps + (2 * p + 1))
                count += 1
    assert count == 54
    print("Original pair evaluations: 54 one-dimensional boundary kernels agree.")


if __name__ == "__main__":
    tables()
    kernels()
