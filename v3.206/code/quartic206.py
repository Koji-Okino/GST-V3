"""Symbolic certificates for the centered fourth power, before either tail.

python -B code/quartic206.py
python -B code/quartic206.py --regenerate

The first command verifies the stored polynomials without any elimination.
The second also solves the homogeneous linear systems over Q(M,c) and
compares every coefficient with the normalized solution. Neither mode
writes files. Both use exact polynomial arithmetic with python-flint.
"""
import argparse
from functools import cache
from itertools import combinations_with_replacement, permutations
import json
from math import comb, factorial, prod
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError("Run without -O or -OO.")
HERE = Path(__file__).resolve().parent
if (HERE / "limit.py").is_file():
    run_path(str(HERE / "limit.py"))

from flint import fmpq_mpoly_ctx

R = fmpq_mpoly_ctx.get(["M", "c"])
M, c = R.gens()
ONE, ZERO = R.constant(1), R.constant(0)


def partitions(n, r=4, lo=0):
    """Sorted nonnegative r-tuples summing to n, in lexicographic order."""
    if r == 1:
        if n >= lo:
            yield (n,)
        return
    for i in range(lo, n // r + 1):
        for tail in partitions(n-i, r-1, i):
            yield (i,) + tail


@cache
def choose(j):
    if j < 0:
        return ZERO
    return prod((c-i for i in range(j)), start=ONE) / factorial(j)


def normal(p):
    s = M - p + 1
    return prod((c-j)*(s-c-j)*(s-j) for j in range(1, p+1))


def decode(p, data):
    # A polynomial is given in the basis M^i (c(s-c))^j with j increasing,
    # then i increasing. Trailing zeroes can be omitted in each row.
    s = M - p + 1
    V = c*(s-c)
    result = {}
    for a, rows in data:
        k = tuple(a)
        assert k not in result and len(rows) <= p+1
        value = ZERO
        for j, row in enumerate(rows):
            assert len(row) <= 3*p-2*j+1
            assert all(type(x) is int for x in row)
            value += R.from_dict({(i, 0): x for i, x in enumerate(row)}) * V**j
        result[k] = value
    assert list(result) == list(partitions(4*p))
    return result


def check(p, vector):
    # Differentiate each product slot separately, retaining repetitions.
    assert vector[(p,)*4] == normal(p)
    derivative = {k: ZERO for k in partitions(4*p-1)}
    mixed = {k: ZERO for k in combinations_with_replacement(range(p), 4)}
    for a, weight in vector.items():
        for pos, j in enumerate(a):
            if j:
                key = tuple(sorted(a[:pos]+(j-1,)+a[pos+1:]))
                derivative[key] += weight * (M-j+1)
        # At a mixed configuration set one exceptional position to zero
        # and the other to -1. Substitute b(z) = U(z)(1+z)^c directly.
        # U_0 is kept formal to record products having fewer than 4 factors.
        expansion = {(): weight}
        for j in a:
            nxt = {}
            for k, v in expansion.items():
                for i in range(min(j+1, p)):
                    key = tuple(sorted(k+(i,)))
                    nxt[key] = nxt.get(key, ZERO) + v * choose(j-i)
            expansion = nxt
        for k, v in expansion.items():
            mixed[k] += v
    assert not any(derivative.values()) and not any(mixed.values())
    assert len(mixed) == comb(p+3, 4)
    print("p", p, "quartets", len(vector), "translation", len(derivative),
          "mixed", len(mixed), "normalization PASS")
    return len(vector), len(derivative), len(mixed)


def primitive(row):
    """Rescale a row over the rational function field, keeping polynomials."""
    row = {j: a for j, a in row.items() if a}
    if not row:
        return {}
    g = next(iter(row.values()))
    for a in row.values():
        g = g.gcd(a)
        if g.is_constant():
            break
    if not g.is_constant():
        row = {j: a/g for j, a in row.items()}
    unit = row[min(row)].leading_coefficient()
    return {j: a/unit for j, a in row.items()}


def solve(p):
    # Build the equations by output monomials, separately from check().
    labels = list(partitions(4*p))
    indices = {a: i for i, a in enumerate(labels)}
    equations = []
    for a in partitions(4*p-1):
        row = {}
        for j in set(a):
            k = list(a)
            k.remove(j)
            k = tuple(sorted(k+[j+1]))
            row[indices[k]] = k.count(j+1)*(M-j)
        equations.append(row)
    for w in range(4*p-4, -1, -1):
        for a in partitions(w):
            if a[-1] >= p:
                continue
            row = {}
            orbit = sorted(set(permutations(a)))
            for j, k in enumerate(labels):
                t = sum((prod(choose(u-v) for u, v in zip(k, b))
                         for b in orbit), start=ZERO)
                if t:
                    row[j] = t
            equations.append(row)
    left = set(range(len(labels)-1))
    back = []
    while left:
        _, _, i, j = min((len(r), len(r[j]), i, j)
                         for i, r in enumerate(equations) for j in r.keys() & left)
        pivot = equations.pop(i)
        left.remove(j)
        back.append((j, pivot))
        for i, row in enumerate(equations):
            if j in row:
                equations[i] = primitive({
                    k: row.get(k, ZERO)*pivot[j] - pivot.get(k, ZERO)*row[j]
                    for k in row.keys() | pivot.keys() if k != j})
    assert not any(equations)
    x = {len(labels)-1: ONE}
    for j, row in reversed(back):
        v = sum((a*x[k] for k, a in row.items() if k != j), start=ZERO)
        x = primitive({j: -v, **{k: y*row[j] for k, y in x.items()}})
    assert len(x) == len(labels)
    scale = normal(p) / x[len(labels)-1]
    return {a: x[j]*scale for j, a in enumerate(labels)}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--regenerate", action="store_true")
    args = parser.parse_args()
    data = json.loads((HERE / "quartic206.json").read_text(encoding="ascii"))
    assert set(data) == {"2", "3", "4", "5"}
    totals = [0, 0, 0]
    for p in range(2, 6):
        vector = decode(p, data[str(p)])
        counts = check(p, vector)
        totals = [x+y for x, y in zip(totals, counts)]
        if args.regenerate:
            assert solve(p) == vector
            print("p", p, "regenerated vector PASS")
    assert totals[0] == 221 and sum(totals[1:]) == 311
    print("PASS quartets, translation and mixed identities", *totals)


if __name__ == "__main__":
    main()
