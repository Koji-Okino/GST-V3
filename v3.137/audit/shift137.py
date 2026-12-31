"""Check (35)-(37) on the full rows, including the triangular row operations."""
from math import comb
from pathlib import Path
import sys

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "code"))
import limit
from endpoint137 import ring, tests


def monomials(d):
    return [(i, n-i) for n in range(d+1) for i in range(n+1)]


def divide(f, g):
    q, rem = divmod(f, g)
    assert not rem
    return q


def transform(f, k, s, x, w):
    # Homogeneous Horner evaluation of s^27 f((x+w)/s^3), also for degree < 9.
    coeff = [{} for _ in range(10)]
    for powers, value in f.terms():
        e = list(powers)
        i, e[k+2] = e[k+2], 0
        coeff[i][tuple(e)] = value
    result = ring.from_dict(coeff[9])
    for i in range(8, -1, -1):
        result = (x+w)*result + s**(27-3*i)*ring.from_dict(coeff[i])
    return result


def check(base, k):
    s, x, y = (ring.gens()[j] for j in (k, k+2, 7-k))
    w = -2*s*s-s
    pi = [0, 0, 0, 0, 0, 0, 0, 1, 2, 9]
    labels, maxima = [], []
    operations = 0
    for name, P in base:
        d = max(e[4]+e[5] for e in P.to_dict())
        reduced = {}
        for i, j in monomials(9-d):
            a, b = (i, j) if k == 2 else (j, i)
            row = transform(P*x**a*y**b, k, s, x, w)
            # Previously reduced rows already have pure multipliers.
            for c in range(a):
                row -= comb(a, c)*w**(a-c)*divide(reduced[c, b], s**(3*(a-c)))
                operations += 1
            reduced[a, b] = row
            plain = reduced[0, 0]
            assert row == x**a*y**b*divide(plain, s**(3*a))
            high = max(e[k]-27+pi[e[k+2]] for e in row.to_dict())
            assert high == max(e[k]-27-3*a+pi[e[k+2]+a] for e in plain.to_dict())
            maxima.append(high)
            labels.append((name, i, j))

    columns = monomials(9)
    powers = [pair[k-2] for pair in columns]
    shift = 3*sum(powers)
    penalty = sum(pi[i] for i in powers)
    assert (len(maxima), sum(maxima), shift, penalty) == (55, -63, 495, 16)
    bound = sum(maxima)+shift-penalty
    assert (bound, bound-4*11) == (416, 372)
    print(str(s), "55 row maxima", *maxima)
    print("Triangular subtractions", operations, "degree bounds", bound, bound-44)
    if k == 2:
        omit = (46, 47, 50)
        assert [labels[n] for n in omit] == [("0125*", 0, 0), ("0135", 0, 0), ("0145*", 0, 0)]
        assert all(maxima[n] == 0 for n in omit)
        keep = [(i, j) for i, j in columns if j < 8]
        assert len(keep) == 52 and all(i == 0 or (i-1, j) in keep for i, j in keep)
        small = sum(h for n, h in enumerate(maxima) if n not in omit)
        small += sum(3*i-pi[i] for i, j in keep)
        assert (small, small-4*11) == (413, 369)
        print("Exceptional degree bounds", small, small-44)


if __name__ == "__main__":
    polynomials = list(tests())
    assert len(polynomials) == 26
    for axis in (2, 3):
        check(polynomials, axis)
