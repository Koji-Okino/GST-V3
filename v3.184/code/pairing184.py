"""Supplementary exact minima for all gaps of coprime pairs.

At top weight t=(e-1)(m-1) the coefficients of a socle functional are
a null vector of the ideal rows. By the perfect pairing, a homogeneous
polynomial of weight w vanishes in A iff every product with a monomial
of weight t-w has zero functional. This tests the whole recurrence.
"""
from pathlib import Path
from runpy import run_path

run_path(str(Path(__file__).resolve().with_name("limit.py")))
from collections import Counter
from functools import cache
from math import factorial, gcd, prod
from flint import fmpq as Q

PAIRS = tuple((e, m) for e in (2, 3) for m in range(e+1, 16) if gcd(e, m)==1) + ((4,5), (4,7), (4,9), (4,11), (5,6), (5,7), (5,8), (5,9), (6,7), (7,8))


@cache
def mons(e, w):
    # Sorted tuples of indices, with repetitions.
    if w == 0:
        return ((),)
    if e < 2 or w < 0:
        return ()
    return mons(e - 1, w) + tuple(t + (e,) for t in mons(e, w - e))


def multiply(a, b):
    return tuple(sorted(a + b))


def coefficient(e, q, w):
    # Generalized multinomial formula at weight w, i.e. index w-q.
    falling = [Q(1)]
    for j in range(w // 2):
        falling.append(falling[-1] * Q(q - j * e, e))
    return {v: falling[len(v)] / prod(factorial(i) for i in Counter(v).values())
            for v in mons(e, w)}


def insert(basis, row):
    """Sparse rational elimination. Return the new pivot, if any."""
    while row:
        i = min(row)
        c = row[i]
        if i not in basis:
            basis[i] = {j: x / c for j, x in row.items()}
            return i
        for j, x in basis[i].items():
            v = row.get(j, 0) - c * x
            if v:
                row[j] = v
            else:
                row.pop(j, None)
    return None


def functional(e, m, t):
    # Choose an ordering only for elimination.
    mon = sorted(mons(e, t), key=lambda x: (len(x), x))
    index = {x: i for i, x in enumerate(mon)}
    basis = {}
    for j in range(1, e):
        poly = coefficient(e, m, m + j)
        for a in mons(e, t - m - j):
            insert(basis, {index[multiply(a, v)]: c for v, c in poly.items()})
    free, = set(range(len(mon))) - basis.keys()
    value = {free: Q(1)}
    for i in sorted(basis, reverse=True):
        value[i] = -sum((c * value[j] for j, c in basis[i].items() if i != j), Q(0))
    return {a: value[i] for i, a in enumerate(mon)}


def minimum(e, m, q, t, socle):
    @cache
    def poly(w):
        return coefficient(e, q, w)

    @cache
    def moment(a):
        return sum((c * socle[multiply(a, b)] for b, c in poly(t - sum(a)).items()), Q(0))

    # Anchor (6) at orders one and two directly in the quotient.
    # Test B=M_1^(r-j), using P2=-2*x_2/e and P3=-3*x_3/e.
    # Each term below has the common sign (-1)^r removed.
    r = t-1-q
    A = moment(())
    assert A    # tests the nonzero normalization at every gap
    if r >= 1:
        B = A - Q(2,e)*moment((2,)) if r >= 2 else Q(0)
        assert (r-1)*B == (e*m+r-e-m)*A
        # A constant shift of all H_j by h*M_j escapes a commutator
        # check. Here the shift by +1 at j=1 must always fail.
        assert (r-1)*B != (e*m+r-e-m+1)*A
        if r >= 2:
            C = A - Q(6,e)*moment((2,))
            if e >= 3 and r >= 3:
                C += Q(3,e)*moment((3,))
            assert (r-2)*C == (e*m+r-2*(e+m))*B + e*m*A

    def works(k):
        # All unknown weight-j coefficients followed by the monic term.
        variables = [v for j in range(2, k + 1) for v in mons(e, j)]
        last = len(variables)
        variables.append(())
        basis = {}
        for i in range(k + 1, t - q + 1):
            for a in mons(e, t - q - i):
                row = {}
                for j, v in enumerate(variables):
                    c = moment(multiply(a, v))
                    if c:
                        row[j] = c
                if insert(basis, row) == last:
                    return False
        return True

    # Multiplication by T preserves feasibility. Check successive orders
    # starting with zero, without assuming any formula for the answer.
    for k in range(t - q + 1):
        if works(k):
            return k
    raise AssertionError("The top weight forces a finite solution.")


def main():
    counts = Counter()
    agree = small = 0
    print("e m q r a b k")
    for e, m in PAIRS:
        assert gcd(e, m) == 1
        t = (e - 1) * (m - 1)
        socle = functional(e, m, t)
        for q in range(1, t):
            if any((q - b * m) % e == 0 for b in range(q // m + 1)):
                continue
            r = t - 1 - q
            k = minimum(e, m, q, t, socle)
            check = 1 if r == 0 else 2 if r in (e, m) else 3 if r in (2*e, 2*m) else 4
            assert min(k, 4) == check
            (a, b), = [(w // e, j) for j in range(r // m + 1)
                       if (w := r - j*m) % e == 0]
            counts[k] += 1
            agree += k == (a+1)*(b+1)
            small += r in (3*e, 3*m, e+m) and k == 4
            print(e, m, q, r, a, b, k)
    assert counts.total() == agree and agree > 130
    print("Nonzero normalizations:", agree, "Base orders and shifted controls:", agree-counts[1])
    print("Exact minima:", *("%d=%d" % (k, counts[k]) for k in sorted(counts)))
    print("Theorem 1, all indices:", counts.total())
    print("Product matches:", agree,
          "Degree four at r in {3e,3m,e+m}:", small)


if __name__ == "__main__":
    main()
