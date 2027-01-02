"""Finite exact checks in Q[X,Y]/(X^(p+1),Y^(p+1)), 3 <= p <= 12.

Use coefficient dictionaries in the original variables, independently of
the formal pair matrices in seed215.py. The rank comparison with the
mass-derivative model is a mathematical input, not a test in this script.
"""
from collections import Counter
from fractions import Fraction
from math import factorial
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError("Run without -O or -OO.")
run_path(str(Path(__file__).resolve().with_name("limit.py")))


def linear(*terms):
    result = {}
    for scalar, f in terms:
        for key, value in f.items():
            result[key] = result.get(key, 0) + scalar*value
    return {key: value for key, value in result.items() if value}


def euler(f, sign):
    return {(i, l): (i+sign*l)*a for (i, l), a in f.items() if i+sign*l}


def check(p, counts):
    def mul(f, g):
        result = {}
        for (i, l), a in f.items():
            for (j, k), b in g.items():
                if i+j <= p and l+k <= p:
                    key = i+j, l+k
                    result[key] = result.get(key, 0) + a*b
        return {key: value for key, value in result.items() if value}

    one = {(0, 0): 1}
    X, Y = {(1, 0): 1}, {(0, 1): 1}
    u, d, z = linear((1, X), (1, Y)), linear((1, X), (-1, Y)), mul(X, Y)
    b = mul(d, d)
    F = linear((2, one), (4, u), (-2, b))

    # Direct product for R, and its alternate expansion in K.
    K = linear((1, one), (4, u), (12, z))
    tail = one
    for _ in range(p-1):
        tail = mul(tail, K)
    R = mul(linear((1, one), (9, u), (72, z)), tail)
    bracket = linear((1, mul(X, linear((1, one), (4, Y)))),
                     (1, mul(Y, linear((1, one), (4, X)))))
    assert R == linear((1, mul(K, tail)), (5, mul(bracket, tail)), (20, mul(z, tail)))
    assert len(R) == (p+1)**2
    counts["coefficients"] += len(R)

    def falling(n, i):
        return factorial(n)//factorial(n-i)

    A = {(i, l): Fraction(a*p**(i+l), falling(p, i)*falling(p, l))
         for (i, l), a in R.items()}

    # Keep the two exponentials scaled by (p!)^2 for integer arithmetic.
    # The products i! l! divide that scale throughout the truncation box.
    scale = factorial(p)**2

    def exponential(k):
        return {(i, l): k**(i+l)*(scale//(factorial(i)*factorial(l)))
                for i in range(p+1) for l in range(p+1)}

    unit = exponential(-4*p)
    assert mul(unit, exponential(4*p)) == {(0, 0): scale**2}

    pairs = []
    for m in range(p+1):
        P = p-m
        C = {(m+i, m+i): Fraction((-4*p*p)**i, factorial(i)*falling(P, i))
             for i in range(P+1)}
        theta = {key: (key[0]-m)*value for key, value in C.items()}
        H = linear((1, mul(u, C)), (Fraction(-1, p), theta))
        pairs.append((C, H))
        assert euler(C, -1) == {}
        assert euler(H, -1) == mul(d, C)
        assert euler(C, 1) == linear((2*m, C), (2*p, mul(u, C)), (-2*p, H))
        assert euler(H, 1) == linear((2*m+2*P+2, H), (2*p, mul(b, C)),
                                     (-2*P-1, mul(u, C)), (-2*p, mul(u, H)))
        counts["actions"] += 4
    assert pairs[-1] == ({(p, p): 1}, {})
    assert mul(unit, A) == linear((scale, pairs[0][0]), (5*scale, pairs[0][1]))
    counts["initial"] += 1

    for m, (C, H) in enumerate(pairs[:-1]):
        P = p-m
        gap = linear((1, H), (-1, mul(u, C)))
        second = linear((1, mul(u, H)), (-1, mul(b, C)), (Fraction(-P, p), gap))
        factor = Fraction(P, 4*p)
        assert pairs[m+1] == (linear((factor, gap)), linear((factor, second)))
        counts["transitions"] += 1

    # Reconstruct the two velocities and the multiplier of v3.214,
    # (52)-(53), with S=X and V=-Y. Compare the first velocity
    # with four times the normalized first operator.
    r, s = linear((1, one), (-1, d)), linear((-1, one), (-1, d))
    r2, s2 = mul(r, r), mul(s, s)
    diff2 = linear((1, r2), (-1, s2))
    diff3 = linear((1, mul(r2, r)), (-1, mul(s2, s)))
    raw_F = linear((1, r2), (1, s2), (4, mul(X, r)), (-4, mul(Y, s)))

    for i in range(p+1):
        for l in range(p+1):
            mon = {(i, l): 1}
            f = mul(unit, mon)
            D, E = euler(f, -1), euler(f, 1)
            for j in (0, 1):
                w = 5+j
                W = 4*p+w
                raw_L = linear((W-i-l, diff2), (4*i, r), (4*l, s))
                raw_T = linear((W-i-l, diff3), (6*i, r2), (6*l, s2))
                assert raw_L == linear((4*(i-l), one), (-4*W, d))
                assert raw_T == linear((2*W+4*(i+l), one), (-12*(i-l), d), (6*W, b))
                assert raw_F == F
                # Intertwine with the actual scaled exponential on each
                # monomial, including X^p, Y^p and the top corner.
                Lf = linear((1, D), (-w, mul(d, f)))
                Tf = linear((2*w, f), (4, E), (-12, mul(d, D)), (6*w-16*p, mul(b, f)))
                Ff = mul(F, f)
                assert mul(unit, mul(raw_L, mon)) == linear((4, Lf))
                assert mul(unit, mul(raw_T, mon)) == linear((1, Tf), (4*p, Ff))
                assert mul(unit, mul(raw_F, mon)) == Ff
                counts["operator_checks"] += 3
            counts["monomials"] += 1


if __name__ == "__main__":
    counts = Counter()
    for p in range(3, 13):
        check(p, counts)
    assert counts == Counter(initial=10, coefficients=805, transitions=75, actions=340,
                             monomials=805, operator_checks=4830)
    print("Exact truncated X,Y arithmetic for 3 <= p <= 12")
    print("Initial vectors and inverse exponential products", counts["initial"])
    print("Initial coefficients", counts["coefficients"])
    print("Pair transitions", counts["transitions"], "D,E actions", counts["actions"])
    print("Basis monomials", counts["monomials"], "offsets 0,1")
    print("Operator comparisons before and after conjugation", counts["operator_checks"], "each")
    print("PASS")
