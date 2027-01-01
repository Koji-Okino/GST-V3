"""Direct monic cancellation depths for pure gaps, by exact integer ranks.

A monomial is a nondecreasing tuple of indices of the coefficients x_i
of W=T^e+sum x_i T^(e-i). For depth c at weight w we work in a direct
sum of c raw spaces, one at each weight q+w+s for s=1,...,c. In each
space we may subtract arbitrary multiples of the defining m tails. Each
lower term of the candidate monic polynomial contributes ONE vector
across all c spaces. The leading vector must belong to their joint span
modulo the tails. The first failed test gives the exact maximum depth.
No multiplier, conductor or Hilbert series formula enters the ranks.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))

from collections import Counter
from functools import cache
from math import factorial, gcd, prod
from flint import fmpz_mat


def generator_pair(e, m, stats, depths):
    bound = e*m
    denominator = e**bound * factorial(bound)
    frobenius = bound-e-m

    @cache
    def monomials(weight, least=2):
        if weight == 0:
            return ((),)
        return tuple((i,)+t for i in range(least, min(weight, e)+1)
                     for t in monomials(weight-i, i))

    @cache
    def expansion(a, k):
        # Coefficient of T^(a-k) in W^(a/e), cleared by the SAME
        # denominator e^(em) (em)! in every block and every vector.
        terms = []
        for t in monomials(k):
            length = len(t)
            assert length <= bound
            divisor = e**length * prod(factorial(j) for j in Counter(t).values())
            scale, remainder = divmod(denominator, divisor)
            assert not remainder
            value = scale * prod(a-i*e for i in range(length))
            if value:
                terms.append((t, value))
        return terms

    def feasible(q, w, c):
        index = {(s, t): i for i, (s, t) in enumerate(
            (s, t) for s in range(1, c+1) for t in monomials(q+w+s))}
        rows = []

        def insert(row, block, monomial, a, k):
            for t, coefficient in expansion(a, k):
                col = index[block, tuple(sorted(monomial+t))]
                row[col] = coefficient

        # These multipliers of the defining tails are local to one block.
        for s in range(1, c+1):
            for ell in range(1, e):
                for t in monomials(q+w+s-m-ell):
                    row = {}
                    insert(row, s, t, m, m+ell)
                    rows.append(row)

        # The unknown coefficient on x_t T^j must be shared across blocks.
        # The unique row with j=w comes last and represents the monic term.
        for j in range(w+1):
            for t in monomials(w-j):
                row = {}
                for s in range(1, c+1):
                    insert(row, s, t, q, q+j+s)
                rows.append(row)

        matrix = fmpz_mat(len(rows), len(index))
        # Integer row normalization AFTER concatenating all blocks preserves
        # the row span over Q. Never divide different blocks of a row separately.
        for i, row in enumerate(rows):
            content = gcd(*row.values())
            for k, value in row.items():
                matrix[i, k] = value//content
        extended = matrix.rank()
        for k in rows[-1]:
            matrix[len(rows)-1, k] = 0
        original = matrix.rank()
        assert extended-original in (0, 1)
        stats["max_rows"] = max(stats["max_rows"], len(rows))
        stats["max_columns"] = max(stats["max_columns"], len(index))
        stats["systems"] += 1
        stats["feasible"] += int(extended == original)
        return extended == original

    seen = set()
    for M, H in ((m, e), (e, m)):
        # Keep p=0 only in the first orientation.
        for p in range(int(H == m), 1+(frobenius-m-1)//H):
            q = frobenius-p*H
            assert q > m and q not in seen
            assert all((q-j*m) % e for j in range(q//m+1))
            seen.add(q)
            values = []
            for w in range(p+1):
                c = 1
                while feasible(q, w, c):
                    c += 1
                    # The maximum weight of the coefficient quotient is
                    # (e-1)(m-1). Beyond it all further blocks are zero.
                    assert q+w+c <= frobenius+1, (M, H, p, q, w, c)
                depth = c-1
                assert depth == w//(e-1), (M, H, p, q, w, depth)
                depths[depth] += 1
                values.append(depth)
            stats["p0" if p == 0 else "H=e" if H == e else "H=m"] += 1
            print(M, H, p, q, *values)
    stats["pairs"] += 1
    stats["gaps"] += len(seen)


if __name__ == "__main__":
    stats = Counter()
    depths = Counter()
    print("M H p q depths_from_w_zero_through_p")
    for e in range(3, 7):
        for m in range(e+1, 22):
            if gcd(e, m) == 1 and (e-1)*(m-1) <= 46 and e*m-e-m > m:
                generator_pair(e, m, stats, depths)
    assert stats["gaps"] == stats["p0"]+stats["H=e"]+stats["H=m"]
    assert stats["systems"]-stats["feasible"] == sum(depths.values())
    assert stats["feasible"] == sum(d*k for d, k in depths.items())
    print("Pairs, gaps, p=0, positive p with H=e, positive p with H=m:",
          stats["pairs"], stats["gaps"], stats["p0"], stats["H=e"], stats["H=m"])
    print("Weights and histogram (depth,count):", sum(depths.values()), sorted(depths.items()))
    print("Systems, feasible, infeasible, exact ranks:", stats["systems"],
          stats["feasible"], stats["systems"]-stats["feasible"], 2*stats["systems"])
    print("Maximum rows and columns:", stats["max_rows"], stats["max_columns"])
