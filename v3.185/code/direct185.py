"""Exact homogeneous linear systems over Q in the centered coefficient ring."""
from pathlib import Path
from runpy import run_path

run_path(str(Path(__file__).resolve().with_name("limit.py")))
from collections import Counter
from functools import cache
from math import gcd
from flint import fmpq


@cache
def monomials(e, w):
    if w == 0:
        return ((),)
    if w < 0 or e < 2:
        return ()
    return monomials(e-1, w) + tuple(v+(e,) for v in monomials(e, w-e))


def mul(a, b):
    return tuple(sorted(a+b))


@cache
def coefficient(e, q, w):
    """[z^w](1 + sum x_i z^i)^(q/e), by logarithmic differentiation."""
    if w == 0:
        return {(): fmpq(1)}
    out = {}
    for i in range(2, min(w, e)+1):
        factor = fmpq((e+q)*i-e*w, e*w)
        for a, c in coefficient(e, q, w-i).items():
            v = mul(a, (i,))
            out[v] = out.get(v, 0) + factor*c
    return {v: c for v, c in out.items() if c}


def insert(basis, row):
    """Sparse row elimination. Every pivot is normalized to one."""
    while row:
        key = min(row)
        factor = row[key]
        if key not in basis:
            basis[key] = {i: c/factor for i, c in row.items()}
            return key
        subtract(row, factor, basis[key])
    return None


def subtract(row, factor, other):
    for i, c in other.items():
        value = row.get(i, 0) - factor*c
        if value:
            row[i] = value
        else:
            row.pop(i, None)


@cache
def ideal(e, m, w):
    """Macaulay basis of D_m in weight w, over Q."""
    order = sorted(monomials(e, w), key=lambda v: (len(v), v))
    idx = {v: i for i, v in enumerate(order)}
    rows = {}
    for j in range(1, e):
        for b in monomials(e, w-m-j):
            insert(rows, {idx[mul(a,b)]: c for a, c in coefficient(e,m,m+j).items()})
    return idx, sorted(rows.items())


@cache
def normal(e, m, q, w, b):
    """Normal form of b times the weight w-wt(b) Laurent coefficient."""
    idx, rows = ideal(e,m,w)
    row = {idx[mul(a,b)]: c for a, c in coefficient(e,q,w-sum(b)).items()}
    for i, pivot in rows:
        if i in row:
            subtract(row, row[i], pivot)
    return row


def unique_remainder(e, m, q, w, variables, system):
    # If all coefficients are determined, use one normal form for their
    # linear combination. This shortcut never discards a free variable.
    x = [fmpq(0)] * (len(variables)-1) + [fmpq(1)]
    for i in sorted(system, reverse=True):
        x[i] = -sum((c*x[j] for j,c in system[i].items()), fmpq(0))
    idx, rows = ideal(e,m,w)
    combination = {}
    for b, factor in zip(variables, x):
        if factor:
            for a, c in coefficient(e,q,w-sum(b)).items():
                key = idx[mul(a,b)]
                combination[key] = combination.get(key, 0) + factor*c
    row = {i:c for i,c in combination.items() if c}
    for i, pivot in rows:
        if i in row:
            subtract(row, row[i], pivot)
    return row


def feasible(e, m, q, k):
    # G=T^k+sum g_j T^(k-j). Use ALL monomials of weight j for each g_j.
    # In the last column the leading coefficient of G must be one.
    variables = [a for j in range(2,k+1) for a in monomials(e,j)] + [()]
    system = {}
    # H=G W^(q/e) satisfies WG H'=(WG'+(q/e)GW')H.
    # If its first pole term is c*T^(-h) with h>=e+k, the coefficient
    # in degree e+k-1-h gives (-h-k-q)c=0. Check the preceding h only.
    for h in range(1, e+k):
        equations = {}
        w = q+k+h
        if len(system) == len(variables)-1:
            if unique_remainder(e,m,q,w,variables,system):
                return False
            continue
        for j, b in enumerate(variables):
            for key, c in normal(e,m,q,w,b).items():
                equations.setdefault(key, {})[j] = c
        for row in equations.values():
            if insert(system, row) == len(variables)-1:
                return False
    return True


def minimum(e, m, q, weight_bound):
    # Search without using a predicted degree. Stop only at the given
    # resource bound if the next trial cannot be tested in full.
    for k in range(1+(weight_bound-q-e+1)//2):
        if feasible(e,m,q,k):
            return k
    return None


def prediction(e, m, q):
    d = gcd(e,m)
    a, b, Q = e//d, m//d, q//d
    (A,B), = [((L*b-Q)//a, a-L)
              for L in range(1,a) if L*b > Q and (L*b-Q)%a == 0]
    assert 0 < A < b and 0 < B < a and Q == a*b-a*A-b*B
    return A, B, A*(e-a+B), B*(m-b+A)


def main():
    print("e m q d A B A(e-a+B) B(m-b+A) k max_weight")
    exact, other = Counter(), Counter()
    pairs, sides, groups = set(), Counter(), Counter()
    for e in range(4,13):
        for m in range(e+1,29):
            d = gcd(e,m)
            if d in (1,e):
                continue
            limit = 35 if e == 12 and m == 14 else 34
            for q in range(d, limit-e+2, d):
                if any((q-i*m)%e == 0 for i in range(q//m+1)):
                    continue
                k = minimum(e,m,q,limit)
                A,B,left,right = prediction(e,m,q)
                if k is None:
                    assert q+2*min(left,right)+e-1 > limit
                    other[e] += 1
                    continue
                assert k == min(left,right) and left != right
                print(e,m,q,d,A,B,left,right,k,q+2*k+e-1,flush=True)
                exact[k] += 1
                groups[d] += 1
                sides[int(right < left)] += 1
                pairs.add((e,m))
            ideal.cache_clear()
            normal.cache_clear()
            coefficient.cache_clear()
    print("Exact minima:", exact.total(), "pairs:", len(pairs))
    print("First / second endpoint:", sides[0], sides[1])
    print("Distribution by d:", *("%d=%d" % (i, groups[i]) for i in sorted(groups)))
    print("Distribution by k:", *("%d=%d" % (i, exact[i]) for i in sorted(exact)))
    print("Beyond the weight window (partial lower checks only):", other.total())


if __name__ == "__main__":
    main()
