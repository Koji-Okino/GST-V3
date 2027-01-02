"""Check (32)-(35) in symbolic boundary classes, without a cutoff in p.

The list (a,b,c,d) is specified by the zero pattern of d, u=c-d,
and v=p-2c. Work in units of t^(b+2c+3d) and write U=t^u, V=t^v.
The common factor t^(2N+c+d) in (32) then has ratio t^2 U^2 V.
"""
from collections import Counter
from itertools import combinations, product
from math import prod
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError("Run without -O or -OO.")
run_path(str(Path(__file__).resolve().with_name("limit.py")))

import sympy as sp

x = sp.Symbol("x")
t = x**2
w, g = 1-x, 1+x


def bracket(i):
    return sum(x**j for j in range(i))


def denominator(sizes):
    return prod(1-x**j for m in Counter(sizes).values() for j in range(1, m+1))


def check_class(d0, u0, v0):
    U = sp.S.One if u0 else sp.Symbol("U")
    V = sp.S.One if v0 else sp.Symbol("V")
    padded = (U**2*V, U*V, U, sp.S.One)  # t^(part-d)
    sizes = padded[:2 if d0 and u0 else 3 if d0 else 4]
    indices = range(len(sizes))
    key = (d0, u0, v0)

    def edge(i, j):
        i, j = sorted((i, j))
        # A pair with the smallest entry d is active precisely when
        # the other entry equals a. Every pair of the first three is active.
        if j == 3 and sizes[i] != sizes[0]:
            return sp.S.One
        return t*sizes[i]*sizes[j]/sizes[0]

    # When d=0 the largest part p exceeds L=p-1.
    loss = 1 if d0 else 1-prod(edge(i, j) for i, j in combinations(indices, 2))
    stars = pairs = 0
    for i, a in enumerate(sizes):
        if a in sizes[:i]:
            continue
        mult = bracket(sizes.count(a))
        shift = prod(b/a for b in sizes[:i])
        cost = 1 if i == 0 and d0 else 1-prod(edge(i, j) for j in indices if j != i)
        stars += mult*shift*cost
        for j in range(i+1, len(sizes)):
            b = sizes[j]
            if b in sizes[i+1:j]:
                continue
            factor = mult*bracket(sizes.count(b)-int(a == b))
            if a == b:
                factor *= x/g
            shift2 = (a/b)*shift*prod(sizes[k]/b for k in range(j) if k != i)
            pairs += factor*shift2*(1-edge(i, j))

    rho = (U*V)**2*(t-1)*(t-x**int(u0))*(t/V-x**(int(v0)+int(u0 and v0)))
    formal = rho/(denominator(padded[:3])*(1 if d0 else w))
    excess = stars-pairs-loss
    if d0 and u0:
        # Only (p,p,0,0) has a residual zero mark. Here V=t^p.
        zero = V**2*(1-t**2-g*(1-t))/w
        assert sp.cancel(excess-x*t*V) == 0
        assert sp.cancel(excess+zero-rho/w-x*t**2*V) == 0  # (34)
        excess += zero
    if u0 and v0:
        # All four positive parts coincide.
        assert sp.cancel(excess-x**5*w**2*g*(1+t)*(1+x+x**2)) == 0  # (33)

    if not u0:
        factor = g**(1+int(not d0)+int(not v0))
    elif not d0 and not v0:
        factor = x*(2+x+x**2)
    else:
        factor = x
    actual = excess/denominator(sizes)-formal
    assert sp.cancel(actual - t**2*U**2*V*factor/(w*(1-t))) == 0, key  # (32)

    # Reconstruct the coefficient of the two index groups in (35).
    # Record offsets from 2d and 2c. Diagonal groups use unordered pairs.
    right = [0] if v0 or (d0 and u0) else [0, 1]
    left = right if u0 else [0] if d0 else [0, 1]
    grouped = sum(x**(i+j)*(x if u0 and i == j else g)
                  for i in left for j in right if not u0 or i <= j)
    assert sp.expand(grouped-factor) == 0, key


if __name__ == "__main__":
    count = 0
    for flags in product((False, True), repeat=3):
        if not all(flags):  # d=u=v=0 would give p=0.
            check_class(*flags)
            count += 1
    print("Boundary list weights (32):", count, "symbolic cases")
    print("Equal parts (33) and exceptional zero mark (34): 2 identities")
    print("Index grouping (35):", count, "symbolic cases")
    print("PASS boundary corrections and index groups")
