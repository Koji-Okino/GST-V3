"""Exact point checks for grouped sampling, including the reversed single block.

Enumerate separate unordered node subsets in each labelled block. Restore slot
orders by factorials. The comparison side uses permutations of the ordinary
nodes only. The final test recovers powers from the inserted residual moments.
"""
from fractions import Fraction as Q
from itertools import combinations, permutations, product
from math import factorial, gcd, prod
from pathlib import Path
from runpy import run_path

run_path(str(Path(__file__).resolve().with_name("limit.py")))


def square(values):
    return prod((u-v)**2 for u, v in combinations(values, 2))


def choose(x, i):
    return prod((x-t for t in range(i)), start=Q(1)) / factorial(i)


def recover(j, d, powers, r):
    """Value of delta(X)^2 X^r from normalized moments; X is not an input.

    c_k is the coefficient of z^k in exp(-sum powers[t] z^t/t).
    Hold c_1,...,c_j fixed. The coefficient of X^i in delta is
    c_{j-i} binom(d+i,i). Divide the derivative of delta^2 X^r by delta.
    Integrate each monomial back using the derivative of c_{j+i+r}
    from v3.193 (12). Those coefficients vanish at X=0 for i+r>0.
    This point check uses only samples with nonzero integration factors.
    """
    c = [Q(1)]
    for k in range(1, 2*j+r+1):
        c.append(-sum(c[k-a]*powers[a] for a in range(1, k+1))/k)
    result = c[j]**2 if r == 0 else Q(0)
    for i in range(j+1):
        if not (i+r):
            continue
        a = i+r-1
        denom = -d*(-1)**a*choose(d-1, a)
        assert denom
        result += (2*i+r)*c[j-i]*choose(d+i, i)*c[j+i+r]/denom
    return result


def compare(e, m, n, i, j, sizes):
    assert gcd(e, m) == 1 and n+2 <= e < m
    assert e*m-(i+1)*e-(j+1)*m > m and (i+1)*(j+1) > n
    limit = m
    if not sizes:
        # Reverse the sampling weights, retaining the original test on m.
        assert e >= max(n, j)+2*i+2
        e, m, i, j, sizes = m, e, j, i, (j,)
    else:
        assert e >= max(n, j)+2*max(sizes)
    assert sum(sizes) == i and min(sizes) > 0 and max(sizes)-min(sizes) <= 1
    g = len(sizes)
    slots = tuple(j+1+c for c in sizes)
    weight = 2*j+sum(k*(k-1) for k in slots)
    assert limit >= n+weight

    # Before slot sampling, center integer nodes with integral weighted mean.
    # All weights are multiplied by e to keep the enumeration integral.
    u = [m*(a+1) for a in range(i)]
    v = [-e*(b+37) for b in range(j)]
    raw = u+v+[0]
    alpha = [e]*i+[m]*j+[m*e-i*e-j*m]
    mean, rem = divmod(sum(x*a for x, a in zip(raw, alpha)), e*m)
    assert mean and rem == 0
    z = [x-mean for x in raw]
    eta, tau = Q(alpha[-1], e), Q(m, e)
    d = (eta-g)/(tau-g)
    assert d not in range(-j, j+1)
    exps = range(1, 2*j+4)
    initial = {t: sum(a*x**t for a, x in zip(alpha, z)) for t in exps}
    assert initial[1] == 0

    # A repeated node within a block has zero Vandermonde. Otherwise each
    # ordering contributes equally. No forcing rules are used to select subsets.
    blocks = [list(combinations(range(len(z)), k)) for k in slots]
    values = {s: factorial(len(s))*square([z[h] for h in s])
              for choices in blocks for s in choices}
    inserts = [(), (1,), (2,), (1, 2), (2, 2, 3), (1, 1, 2, 3)]
    sums = [0]*len(inserts)
    count = kept = 0
    for assignment in product(*blocks):
        count += 1
        left = alpha.copy()
        coeff = 1
        for s in assignment:
            for h in s:
                coeff *= left[h]
                left[h] -= e
            if not coeff:
                break
        if not coeff:
            continue
        kept += 1
        assert all(sum(h < i for h in s) == c for s, c in zip(assignment, sizes))
        assert left == [0]*i+[m-g*e]*j+[alpha[-1]-g*e]
        coeff *= prod(values[s] for s in assignment)
        powers = {t: initial[t]-e*sum(z[h]**t for s in assignment for h in s)
                  for t in exps}
        if kept == 1:
            first = powers
        assert powers == first
        for ix, part in enumerate(inserts):
            sums[ix] += coeff*prod(powers[t] for t in part)
    repeat = prod(factorial(c) for c in sizes)
    assert kept*repeat == factorial(i)

    # Compute the grouped expression independently, using uncentered
    # differences. Permutations label the blocks, including equal-sized ones.
    starts = [sum(sizes[:k]) for k in range(g)]
    ordinary = sum(prod(square(p[a:a+c]) for a, c in zip(starts, sizes))
                   for p in permutations(u))
    grouped, rem = divmod(ordinary, repeat)
    assert not rem and grouped > 0
    D0 = grouped*square(v+[0])**g*prod((a-b)**2 for a in u for b in v+[0])
    scalar = prod(factorial(k) for k in slots)
    scalar *= prod((eta-h)*(tau-h)**j for h in range(g))
    H = {t: (tau-g)*sum((b-mean)**t for b in v)+(eta-g)*(-mean)**t
         for t in exps}
    assert all(first[t] == e*H[t] for t in exps)
    for part, val in zip(inserts, sums):
        assert Q(val, e**(sum(slots)+len(part))) == scalar*D0*prod(H[t] for t in part)
    # The common residual moments were actually measured on every survivor.
    # Recover the extra squared differences and the translated origin powers.
    normalized = {t: Q(first[t], m-g*e) for t in exps}
    D = D0*prod(b*b for b in v)
    for r in range(4):
        lhs = Q(sums[0], e**sum(slots))*recover(j, d, normalized, r)
        assert lhs == scalar*D*(-mean)**r != 0
    return count, kept, int(d < 0), len(inserts)


if __name__ == "__main__":
    # (e, m, n, i, j, block sizes); () requests the reversed single block.
    cases = [
        (7,19,2,1,1,(1,)), (17,23,3,3,1,(1,1,1)),
        (29,41,3,3,2,(2,1)), (13,43,4,3,2,(1,2)),
        (11,31,4,4,1,(2,2)), (23,43,5,5,1,(2,3)),
        (29,61,5,5,2,(3,2)), (37,41,4,4,1,(2,1,1)),
        (43,47,5,6,1,(2,2,2)), (17,71,6,6,2,(3,3)),
        (41,73,6,4,3,(2,2)), (10,43,4,5,1,(3,2)), (11,67,3,4,3,(4,)),
        (11,37,3,1,2,()), (13,53,4,2,3,()), (17,79,4,4,2,()), (23,97,6,5,3,())
    ]
    rows = [compare(*case) for case in cases]
    total, kept, negative, sums = map(sum, zip(*rows))
    print("Samples", len(rows), "reversed", sum(not row[-1] for row in cases),
          "negative residual ratios", negative)
    print("Labelled block subset assignments", total, "survivors", kept)
    print("Block sums including insertions", sums, "conductor identities", 4*len(rows))
