"""Extra exact checks by sparse elimination in the projected ring.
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



cases=(root/'data/projection193.tsv').read_text('ascii').splitlines()[1:]
for line in cases:
    e,m,q,L,lo,w,h,b=map(int,line.split())
    assert rank_test(e,m,q,lo,L)==(w,h,b,b+1)
print('Sparse integer elimination agrees for',len(cases),'projections.')
