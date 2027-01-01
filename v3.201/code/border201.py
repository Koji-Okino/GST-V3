"""The first j=3 subtraction, directly in centered coordinates.

Use the presentations of (45)-(46) in degrees u=6,5. At fixed weight
the monomial order is lexicographic on (T degree, 0, -z2 degree, ...).
At each step multiply the preceding bases by individual variables.
If an immediate divisor was already reduced, its known reduction gives a
combination of smaller monomials, recursively. All lookups use only the
border: if a is a variable times a basis monomial, removing a different
variable still leaves a variable times a basis monomial, by divisor closure.

Reduce the defining equations, then differences from multiplying a lower
monomial in the two possible orders. Every pivot is a true relation. Stop
when the spanning set has the dimension of the complete intersection (46),
which certifies independence. This uses the Hilbert series of B_u, never
the predicted cokernel, simultaneous quotient or alternating sum. Smaller
terms than a T-free term are T-free. Thus the surviving T-free monomials
span exactly the centered image. Differentiate the surviving monomials
and express the outputs in the second quotient to compute (48).

In the prime field use the same finite presentation. Translation preserves
the differential identity (29), which is triangular in the initial tails.
After truncation to D of degree <= u and its power B through H, the first
u Taylor relations impose M*D*B' = H*D'*B by degree. The other initial
tails follow by the same recurrence through H+M-1. At any root the
multiplicities satisfy M*ord(B)=H*ord(D) modulo the prime and hence over
Z because the prime exceeds M*H. Coprimality and u<M force D=1, proving
the same complete intersection dimensions. The modular check concerns
these two finite quotients. It does not assume a positive-characteristic
version of the Laurent coefficient theorem.
"""

from pathlib import Path
from runpy import run_path

run_path(str(Path(__file__).resolve().with_name("limit.py")))
from math import comb
from functools import cache
import argparse
from flint import nmod, nmod_poly, nmod_mat, fmpz, fmpq, fmpq_poly, fmpq_mat

parser = argparse.ArgumentParser(allow_abbrev=False)
parser.add_argument(
    "--rational", action="store_true", help="Use exact rational arithmetic (slow)."
)
options = parser.parse_args()
P = 1000003
assert fmpz(P).is_prime() and P > 9 * 10
if options.rational:
    Vec, scalar, matrix = fmpq_poly, fmpq, fmpq_mat
else:

    def Vec(row=None):
        return nmod_poly([] if row is None else row, P)

    def scalar(a, b):
        return nmod(a, P) / b

    def matrix(a, b):
        return nmod_mat(a, b, P)


def times(a, i):
    return (a[0], *a[1:i], a[i] - 1, *a[i + 1 :]) if i > 1 else (a[0] + 1, *a[1:])


def quotient(M, H, p):
    # Variables are T, z_2,...,z_M. Exponents of z_i are negated.
    unit = (0,) * (M + 1)
    variables = range(1, M + 1)
    basis = [(unit,)]
    cols = [{unit: 0}]
    mult = [{}]
    tails = [Vec([1])]
    powers = [Vec([1])]
    dims = [1]
    for i in range(1, p + 1):
        old = dims[:]
        dims = [0] * (len(old) + H)
        for w in range(len(dims)):
            dims[w] = (
                (old[w] if w < len(old) else 0)
                + (dims[w - i] if w >= i else 0)
                - (old[w - H - i] if 0 <= w - H - i < len(old) else 0)
            )
    for w in range(1, p * H + 1):
        border = {times(a, i) for i in variables if i <= w for a in basis[w - i]}
        active = []
        index = {}

        def prev(a, i):
            return (a[0] - 1, *a[1:]) if i == 1 else (*a[:i], a[i] + 1, *a[i + 1 :])

        def choices(a):
            return (i for i in variables if a[0 if i == 1 else i])

        for a in sorted(border):
            if all(prev(a, i) in cols[w - i] for i in choices(a)):
                index[a] = len(active)
                active.append(a)
        rules = {}

        def put(vec):
            while vec:
                k = vec.degree()
                if k in rules:
                    vec = vec - rules[k] * vec[k]
                else:
                    rules[k] = vec * (scalar(1, 1) / vec[k])
                    return

        @cache
        def lift(a):
            if a in index:
                return Vec([0] * index[a] + [1])
            for i in choices(a):
                b = prev(a, i)
                if b not in cols[w - i]:
                    return apply(mult[w - i][b], i)
            raise AssertionError(a)

        def apply(v, i):
            out = Vec()
            for a, c in zip(basis[w - i], v):
                if c:
                    out += lift(times(a, i)) * c
            return out

        # The H/M tail of Z. Once w exceeds H, earlier tails are zero.
        if w <= H + M - 1:
            v = Vec()
            for i in range(max(2, w - H), min(w, M) + 1):
                v += apply(tails[w - i], i) * scalar((M + H) * i - M * w, M * w)
            if w > H:
                put(v)
        # The Taylor coefficients d_{p+1},...,d_M.
        if p < w <= M:
            u = apply(powers[w - 1], 1) * comb(M, w)
            for i in range(2, w + 1):
                u += apply(powers[w - i], i) * comb(M - i, w - i)
            put(u)
        # Every difference is a consequence of earlier ideal relations.
        # A complete intersection length check certifies spanning suffices.
        needed = len(active) - dims[w]
        if len(rules) < needed:
            for i in variables:
                for j in range(1, min(w - i + 1, i)):
                    for a in basis[w - i - j]:
                        ai, aj = times(a, i), times(a, j)
                        if ai in cols[w - j] or aj in cols[w - i]:
                            continue
                        put(apply(mult[w - j][ai], j) - apply(mult[w - i][aj], i))
                        if len(rules) == needed:
                            break
                    if len(rules) == needed:
                        break
                if len(rules) == needed:
                    break
        assert len(rules) == needed, (w, len(rules), needed)
        free = [i for i in range(len(active)) if i not in rules]
        basis.append(tuple(active[i] for i in free))
        cols.append({a: i for i, a in enumerate(basis[w])})
        out = []

        def reduce(v):
            z = Vec()
            for i, c in enumerate(v):
                if c:
                    z += out[i] * c
            return z

        for k in range(len(active)):
            if k in rules:
                row = -rules[k]
                row[k] = 0
                out.append(reduce(row))
            else:
                out.append(Vec([0] * cols[w][active[k]] + [1]))
        if w <= H:
            tails.append(reduce(v))
        if w <= M:
            powers.append(reduce(apply(powers[w - 1], 1)))
        mult.append(
            {a: out[index[a]] if a in index else reduce(lift(a)) for a in border}
        )
        lift.cache_clear()
        assert len(basis[w]) == dims[w]
    return basis, cols, mult


def check(M, H, p):
    bs, _, _ = quotient(M, H, p)
    del _
    bt, ct, mt = quotient(M, H, p - 1)
    q = []
    for w in range(1, len(bs)):
        target = bt[w - 1] if w <= len(bt) else ()
        D = matrix(len(bs[w]), len(target))
        for i, a in enumerate(bs[w]):
            if not a[0] or not target:
                continue
            b = (a[0] - 1, *a[1:])
            if b in ct[w - 1]:
                D[i, ct[w - 1][b]] = a[0]
                continue
            v = Vec([1])
            k = 0
            for j, r in enumerate(b):
                if j == 1:
                    continue
                j = max(1, j)
                for _ in range(abs(r)):
                    val = Vec()
                    for c, u in zip(v, bt[k]):
                        if c:
                            val += mt[k + j][times(u, j)] * c
                    v = val
                    k += j
            for j, c in enumerate(v):
                D[i, j] = a[0] * c
        assert D.rank() == len(target)
        q.append(sum(a[0] > 0 for a in bs[w]) - len(target))
    assert (
        len(q) == 60
        and min(q) == 0
        and sum(q) == 978
        and q[46] == 1
        and not any(q[47:])
    )
    print("M H n p q", M, H, M - p - 1, p, (M - p - 1) * H - M)
    print("B dimensions", sum(map(len, bs)), sum(map(len, bt)))
    print(
        "Cokernel weights total top",
        len(q),
        sum(q),
        max(i for i, a in enumerate(q) if a),
    )
    print("Q", *q)


if __name__ == "__main__":
    check(9, 10, 6)
