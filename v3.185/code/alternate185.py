"""Recheck 53 minima and certify 31 additional cases by integer nullspaces over Q.

Use only triples and claimed minima from direct185.log for the first 53.
For further cases bracket the candidate from (24) by direct tests.  The two
Laurent quotients in (5) and its reversal give a cutoff different from (6).
Expand directly by the multinomial formula.  Introduce fresh variables for
the ideal multiples at each weight, with no quotient normal-form routine.
"""
from pathlib import Path
from runpy import run_path

run_path(str(Path(__file__).resolve().with_name("limit.py")))
from collections import Counter
from functools import cache
from math import factorial, gcd, prod
from flint import fmpz_mat


@cache
def terms(e, w):
    """Exponent vectors of weight w, ordered by exponents of x_2,...,x_e."""
    if e == 1:
        return ((),) if w == 0 else ()
    return tuple(v + (j,) for j in range(w // e + 1)
                 for v in terms(e - 1, w - e*j))


def scale(e, w):
    # The total number of variables in a monomial is at most floor(w/2).
    return e**(w//2) * factorial(w//2)


@cache
def expansion(e, power, w):
    """Multinomial expansion at weight w times the common integer scale."""
    out = []
    for v in terms(e, w):
        length = sum(v)
        denom = e**length * prod(map(factorial, v))
        ratio, rem = divmod(scale(e, w), denom)
        assert rem == 0
        out.append((v, ratio * prod(power - e*i for i in range(length))))
    return out


def columns(e, power, w, factors):
    """Column for each monomial x^b times the series at weight w-wt(b)."""
    index = {v: i for i, v in enumerate(terms(e, w))}
    mat = fmpz_mat(len(index), len(factors))
    for j, (weight, b) in enumerate(factors):
        ratio = scale(e, w) // scale(e, weight)
        for v, coeff in expansion(e, power, weight):
            key = tuple(x+y for x, y in zip(v, b))
            mat[index[key], j] = coeff * ratio
    return mat


def integer_rows(rows):
    # Divide each row by its content to keep subsequent products small.
    for row in rows:
        g = gcd(*row)
        if g:
            yield [a//g for a in row]


def test(e, m, q, n, cutoff):
    # Coordinates of G in this fixed basis, first coordinate = leading scalar.
    mon = [(j, v) for j in range(n+1) for v in terms(e, j)]
    basis = fmpz_mat([[int(i == j) for j in range(len(mon))]
                      for i in range(len(mon))])
    for h in range(1, cutoff+1):
        w = q + n + h
        g = columns(e, q, w, [(w-j, v) for j, v in mon]) * basis
        mu = [(m+i, v) for i in range(1, e) for v in terms(e, w-m-i)]
        # Unknowns are coefficients in the surviving basis followed by
        # independent copies of the multipliers for C_i(m) in weight w.
        if mu:
            ideal = columns(e, m, w, mu)
            block = fmpz_mat([a+b for a, b in zip(g.tolist(), ideal.tolist())])
        else:
            block = g
        ker, dim = block.nullspace()
        if not dim:
            return False
        projected = fmpz_mat([row[:dim] for row in ker.tolist()[:basis.ncols()]])
        next_rows = list(integer_rows((basis * projected).transpose().tolist()))
        if not any(row[0] for row in next_rows):
            return False
        # Projection need not preserve independence. Take a Q-basis again.
        reduced, _, rank = fmpz_mat(next_rows).rref()
        basis = fmpz_mat(list(integer_rows(reduced.tolist()[:rank]))).transpose()
    return True


def denominator(e, m, q):
    # W^(q/e) = Z^L/W^A = W^(b-A)/Z^B, with q=mL-eA=e(b-A)-mB.
    # For a monic denominator of degree s, a first negative term at
    # T^(-h), h>s, would survive at T^(s-h) on clearing it. Hence the
    # first s coefficients suffice, without using the differential test.
    d = gcd(e, m)
    a, b = e//d, m//d
    L = next(i for i in range(1, a) if (m*i-q) % e == 0)
    A, B = (m*L-q)//e, a-L
    assert 0 < A < b and 0 < B < a and q == e*(b-A)-m*B
    return min(e*A, m*B)


def additional_inputs(known):
    # The original 277 inputs, apart from the 53 bracketed above.
    # Test a candidate only if this cutoff is within the same weight cap.
    pending = 0
    for e in range(4, 13):
        for m in range(e+1, 29):
            d = gcd(e, m)
            if d in (1, e):
                continue
            limit = 35 if (e, m) == (12, 14) else 34
            reachable = {e*i + m*j for i in range(limit//e + 1)
                         for j in range(limit//m + 1)}
            for q in range(d, limit-e+2, d):
                if q in reachable or (e, m, q) in known:
                    continue
                pending += 1
                target = e*m - e - m - q
                k = min((i+1)*(1+(target-e*i)//m)
                        for i in range(target//e + 1) if (target-e*i) % m == 0)
                s = denominator(e, m, q)
                if q+k+s <= limit:
                    yield e, m, q, k, s
    assert pending == 224


def main():
    path = Path(__file__).resolve().parents[1] / "results" / "direct185.log"
    rows = [tuple(map(int, line.split())) for line in path.read_text().splitlines()
            if line and line[0].isdigit()]
    assert len(rows) == len({row[:3] for row in rows}) == 53
    print("e m q k denominator-degree max-weight feasible-at-k-1 feasible-at-k")
    counts = Counter()
    for row in rows:
        e, m, q = row[:3]
        k = row[-2]
        s = denominator(e, m, q)
        # Multiplication by T sends any lower solution to degree k-1.
        answers = tuple(test(e, m, q, n, s) for n in (k-1, k))
        assert answers == (False, True), (e, m, q, k, answers)
        counts[gcd(e, m)] += 1
        print(e, m, q, k, s, q+k+s, *map(int, answers), flush=True)
    print("Rechecked minima:", sum(counts.values()))
    print("Distribution by d:", *(f"{d}={counts[d]}" for d in sorted(counts)))

    known = {row[:3] for row in rows}
    extra = list(additional_inputs(known))
    assert len(extra) == 31
    print("Further cases using the denominator cutoff")
    print("e m q k denominator-degree max-weight feasible-at-k-1 feasible-at-k")
    for e, m, q, k, s in extra:
        answers = tuple(test(e, m, q, n, s) for n in (k-1, k))
        assert answers == (False, True), (e, m, q, k, answers)
        counts[gcd(e, m)] += 1
        print(e, m, q, k, s, q+k+s, *map(int, answers), flush=True)
    print("Further minima:", len(extra), "total minima:", sum(counts.values()))
    print("Distribution by d:", *(f"{d}={counts[d]}" for d in sorted(counts)))


if __name__ == "__main__":
    main()
