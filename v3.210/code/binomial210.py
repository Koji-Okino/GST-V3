"""Direct binomial expansion and triangular reduction for Theorem 3.

Run from the distribution root with python -B code/binomial210.py.
The expected series are read for comparison after elimination.

Presentation. Write a=min(M,H), b=max(M,H), Z=1+sum_i z_i x^i.  For
t=b,q generate [x^w] Z^(t/a) directly by the multinomial formula in weights
t+1,...,t+a-1. These generate the full tail over Q: the recurrence from
a Z (Z^(t/a))' = t Z' Z^(t/a) has a zero last multiplier at w=t+a
and then uses only the preceding a zero coefficients. The finite list
has denominators prime to 1009. Its reduction gives a dimension upper
bound. No assertion about infinite power series modulo 1009 is needed.

Why the cross-check suffices. Every substitution comes from a monic
ideal element. Substituting into a defining equation or subtracting two
reductions of the same monomial gives another ideal element. All row
operations preserve ideal membership. Thus even a subset of the rows
gives an upper bound by counting the monomials left after triangular
reduction. Matching that upper bound in total with the stable-set lower
bound (47) proves equality separately in each weight. No assumption
that every S-pair has been checked is needed for this certificate.

Algorithm. At each weight w, use the earlier monic leading monomials g
and their replacements g -> tail(g), strictly lower in lexicographic
order at the same weight. For each monomial u divisible by some g, retain
one triangular substitution. If there are several possible g, impose
differences between substitutions. Group these choices by connectivity:
two choices lie in one group when u/g and u/h share a variable, or
when a chain of such pairs connects them.
Use just one representative per component. This selection only affects the strength of the upper bound.
We need only that every resulting row is an ideal element. We never
assume that the selected differences form a generating set.

A zero block of length a in the bounds forces all later components
to vanish, since the largest variable weight is a.
"""

from pathlib import Path
from runpy import run_path
BASE = Path(__file__).resolve().parents[1]
run_path(str(BASE / "code/limit.py"))
import os
os.environ["OPENBLAS_NUM_THREADS"] = os.environ["OMP_NUM_THREADS"] = "1"
from functools import cache
from math import factorial, isqrt
from flint import nmod_mat
import numpy as np

P = 1009
assert all(P % i for i in range(2, isqrt(P) + 1))
CASES = ((4,15,7), (4,16,7), (5,10,9), (5,11,9), (6,9,11),
         (6,11,10), (7,8,13), (8,9,14), (8,10,13))


def monomials(w, j):
    """Exponent tuples indexed by j,j-1,...,2 in descending lex order."""
    if j == 2:
        if w % 2 == 0:
            yield (w // 2,)
        return
    for e in range(w // j, -1, -1):
        for suffix in monomials(w - j*e, j - 1):
            yield (e,) + suffix


def code(exponents):
    # Python integer in base 256; all exponents at most 79.
    return int.from_bytes(bytes(exponents), "big")


def first(mask):
    return (mask & -mask).bit_length() - 1


def components(mask, exponents, blocked):
    """Each variable joins all choices dividing u after removing it."""
    groups = []
    for i, e in enumerate(exponents):
        if not e:
            continue
        subset = mask & ~blocked[i][e-1]
        if not subset:
            continue
        if subset == mask:
            return [mask]
        disjoint = []
        for g in groups:
            if g & subset:
                subset |= g
            else:
                disjoint.append(g)
        if subset == mask:
            return [mask]
        groups = disjoint + [subset]
    assert sum(groups) == mask
    return groups


def coefficient(t, a, exponents):
    # Falling factorial of t/a divided by the multiplicity factorials.
    r = t * pow(a, -1, P) % P
    v = 1
    for j in range(sum(exponents)):
        v = v * (r-j) % P
    for e in exponents:
        v = v * pow(factorial(e), -1, P) % P
    return v


def series(a, b, q):
    # blocked[i][e] marks pivots whose exponent in variable i exceeds e.
    blocked = [[0]*80 for _ in range(a-1)]
    pivots = []
    dimensions = [1]
    pairs = defining = 0
    for w in range(1, 160):
        standard, substitutions, overlaps = [], {}, []
        generators = [t for t in (b,q) if t < w < t+a]
        source = []
        all_pivots = (1 << len(pivots)) - 1
        for exps in monomials(w, a):
            u = code(exps)
            if generators:
                source.append((u, exps))
            mask = all_pivots
            for i, e in enumerate(exps):
                mask &= ~blocked[i][e]
            if not mask:
                standard.append((u, exps))
                continue
            substitutions[u] = first(mask)
            if mask & (mask-1):
                choices = components(mask, exps, blocked)
                if len(choices) > 1:
                    overlaps.append((u, [first(g) for g in choices]))

        n = len(standard)
        index = {u:k for k,(u,_) in enumerate(standard)}
        # Inputs to each sum of products are residues; keep a signed bound.
        assert (len(source) + n + 2)*P**2 < 2**63

        def replacement(u, i):
            g, tail = pivots[i]
            v = np.zeros(n, dtype=np.int64)
            for x, c in tail:
                v += c * normal(u-g+x)
            return v % P

        @cache
        def normal(u):
            if u in substitutions:
                return replacement(u, substitutions[u])
            v = np.zeros(n, dtype=np.int64)
            v[index[u]] = 1
            return v

        rows = []
        for t in generators:
            v = np.zeros(n, dtype=np.int64)
            for u, exps in source:
                v += coefficient(t, a, exps) * normal(u)
            rows.append(v % P)
            defining += 1
        for u, ids in overlaps:
            v = replacement(u, ids[0])
            for i in ids[1:]:
                rows.append((v - replacement(u, i)) % P)
                pairs += 1
        normal.cache_clear()
        rank = 0
        if rows and n:
            rr, rank = nmod_mat(np.array(rows).tolist(), P).rref()
            for row in rr.tolist()[:rank]:
                k = next(i for i,c in enumerate(row) if c)
                g, exps = standard[k]
                tail = [(u, -int(c) % P) for (u,_),c in
                        zip(standard[k+1:], row[k+1:]) if c]
                assert all(x < g for x,c in tail)
                assert (len(tail)+1)*P**2 < 2**63
                bit = 1 << len(pivots)
                for i,e in enumerate(exps):
                    for j in range(e):
                        blocked[i][j] |= bit
                pivots.append((g,tail))
        dimensions.append(n-rank)
        if w >= a and not any(dimensions[-a:]):
            assert defining == 2*(a-1)
            return dimensions[:-a], len(pivots), pairs, defining
    raise ArithmeticError("No terminating block of zeros")


def main(path):
    count = length = 0
    print("Direct binomial coefficients and graded elimination modulo", P)
    print("p H M q entries length pivots overlaps generators")
    for i, (p,H,M) in enumerate(CASES):
        q = (M-p-1)*H-2*M
        C, ng, ns, nr = series(min(M,H), max(M,H), q)
        lines = Path(path).read_text(encoding="ascii").splitlines()
        assert list(map(int, lines[4*i].split()[-12:-7])) == [p,H,M,q,sum(C)]
        assert lines[4*i+1].split() == ["C"] + list(map(str, C))
        print(p,H,M,q,len(C),sum(C),ng,ns,nr,flush=True)
        count += len(C)
        length += sum(C)
    assert (count, length) == (413, 21946)
    print("Series, coefficients, total length",len(CASES),count,length)


if __name__ == "__main__":
    main(BASE / "results/small210.log")
