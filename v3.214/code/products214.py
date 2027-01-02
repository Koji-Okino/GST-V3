"""Exact ranks of products of normalized four-point moments in both factors.

All arithmetic is integral. For a=2/H use internal differences H*S,H*V.
The matrix rows are all products of a given weight, with each moment
multiplied by 2*H. No formulas from the six-point fiber or the two
truncation proof enter the construction of the rows.
"""
from functools import cache
from math import comb, gcd

from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))

if not __debug__:
    raise RuntimeError("Run without -O or -OO.")

from flint import fmpz_mat


def partitions(total, low=2):
    if total == 0:
        yield ()
    for first in range(low, total+1):
        for tail in partitions(total-first, first):
            yield (first,) + tail


def check(p, H):
    # Work first in Z[S,V]/(S^(p+1),V^(p+1)). Individual positions can
    # have linear terms. Only after summation do we pass to the cusp basis.
    one = {(0, 0): 1}
    indices = [0, *range(2, p+1)]
    basis = [(i, j) for i in indices for j in indices]
    assert len(basis) == p*p

    def mul(left, right):
        acc = {}
        for (i, j), a in left.items():
            for (r, s), b in right.items():
                if i+r <= p and j+s <= p:
                    t = (i+r, j+s)
                    acc[t] = acc.get(t, 0) + a*b
        return {t: x for t, x in acc.items() if x}

    # sqrt(1-4z) = 1-2*sum_{i>=1} Catalan(i-1)*z^i.
    z = {(2, 0): H-2, (0, 2): H-2}
    d = one.copy()
    term = one
    for i in range(1, p+1):
        term = mul(term, z)
        catalan, rem = divmod(comb(2*i-2, i-1), i)
        assert rem == 0
        for t, val in term.items():
            d[t] = -2*catalan*val
    assert mul(d, d) == {(0, 0): 1, (2, 0): -4*(H-2), (0, 2): -4*(H-2)}

    # Raise the four doubled positions separately to successive powers.
    positions = []
    for sign, direction in [(1, (1, 0)), (-1, (0, 1))]:
        for mass, offset in [(2, 2*(H-2)), (H-2, -4)]:
            node = {t: sign*x for t, x in d.items()}
            node[direction] = offset
            positions.append((mass, node))
    powers = [one]*4
    moments = {}
    stop = 2*p+4
    for weight in range(1, stop+1):
        result = {}
        for i, (mass, node) in enumerate(positions):
            powers[i] = mul(powers[i], node)
            for t, val in powers[i].items():
                result[t] = result.get(t, 0) + mass*val
        f = {t: x for t, x in result.items() if x}
        assert all(i != 1 and j != 1 for i, j in f)
        assert all((-1)**(i+j+weight)*x == f.get((j, i), 0)
                   for (i, j), x in f.items())
        moments[weight] = f
    assert not moments[1] and moments[2] == {(0, 0): 2*H}

    @cache
    def product(parts):
        return mul(moments[parts[0]], product(parts[1:])) if parts else one

    first = {}
    count = 0
    ranks = []
    for j in range(stop+1):
        rows = []
        for parts in partitions(j):
            row = product(parts)
            rows.append([row.get(t, 0) for t in basis])
        # Weight one gives the empty matrix, with p^2 columns.
        A = fmpz_mat(rows) if rows else fmpz_mat(0, p*p)
        r = A.rank()
        count += A.nrows()
        ranks.append(r)
        target = p*(p+(-1)**j)//2
        if r == target:
            first.setdefault(j % 2, j)
        if j < 2:
            expected = 1-j
        elif j <= 2*p:
            expected = 1+comb(j//2, 2)
        else:
            expected = target
        assert r == expected, (p, H, j, r, expected)
    assert first == {1: 2*p+1, 0: 2*p+2}
    product.cache_clear()
    print("p H", p, H, "products", count, "ranks", *ranks)
    return stop+1, count


if __name__ == "__main__":
    cases = admissible = weights = products = 0
    for p in range(3, 11):
        for H in (7, 8, 13, 37, 41):
            n, count = check(p, H)
            cases += 1
            admissible += int(gcd(2*p, H) == 1 and (p-1)*H-4*p > max(2*p, H))
            weights += n
            products += count
    print("Cases", cases, "admissible", admissible, "formal", cases-admissible)
    print("Weights", weights, "products", products, "first full parity weights", 2*cases)
