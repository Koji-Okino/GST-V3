"""A second prime check via integrated orbits and three transfer matrices.

Only the integrated-block expansion is shared with integral214.py. The
seed identity is first checked over the rationals. Subsequent row spaces
are computed modulo 1009. Modular ranks give lower bounds in characteristic
zero, not upper bounds there.
"""
from collections import defaultdict
from math import comb, factorial, lcm
from pathlib import Path
from runpy import run_path

if not __debug__:
    raise RuntimeError("Run without -O or -OO.")

from flint import nmod_mat

LIB = run_path(str(Path(__file__).resolve().with_name("integral214.py")))
PRIME = 1009


def from_orbits(p, totals):
    """Expand sum_m C_m/prod(m_i!) prod_i(1+i*x+[i=1]*y)^m_i."""
    F, _ = LIB["integrate_blocks"](p, totals)
    coeffs = {m: c/LIB["factorials"](m) for m, c in F.items()}
    den = lcm(*(z.denominator for z in coeffs.values()))
    poly = defaultdict(int)
    for m, c in coeffs.items():
        # Clear a single common denominator before accumulating.
        a = [c.numerator*(den//c.denominator)]
        for h, r in enumerate(m[1:], 2):
            for _ in range(r):
                a = [a[0], *(t+h*s for s, t in zip(a, a[1:])), h*a[-1]]
        # Coefficient of y^j in (1+x+y)^m_1.
        for j in range(m[0]+1):
            for i in range(m[0]-j+1):
                k = comb(m[0], j)*comb(m[0]-j, i)
                for r, val in enumerate(a):
                    poly[i+r, j] += k*val
    c0 = poly[0, 0]
    assert c0 and c0 % PRIME and den % PRIME
    assert all(v % c0 == 0 for v in poly.values())
    actual = {ij: v//c0 for ij, v in poly.items() if v}

    # Compare all terms, including possible exponents above a truncation.
    expected = {(0, 0): 1, (1, 0): 9, (0, 1): 9, (1, 1): 72}
    for _ in range(p-1):
        updated = defaultdict(int)
        for (i, j), val in expected.items():
            updated[i, j] += val
            updated[i+1, j] += 4*val
            updated[i, j+1] += 4*val
            updated[i+1, j+1] += 12*val
        expected = updated
    assert actual == expected and len(actual) == (p+1)**2
    return actual, len(F)


def prediction(p):
    """Extract coefficients directly from the two infinite geometric tails."""
    shift = 4*p+4
    last = shift+2*p
    plus = [0]*(last+1)
    minus = [0]*(last+1)
    J = [0, *range(2, p+1)]
    for i in J:
        for j in J:
            if i <= j:
                plus[shift+i+j] += 1
            if i < j:
                minus[shift-1+i+j] += 1
    for k in range(2, last+1):
        plus[k] += plus[k-2]
        minus[k] += minus[k-2]
    return [plus[k]+minus[k] for k in range(shift, last+1)]


def transfers(p, monomials):
    """Row action on S^i V^j with the homogeneous d coordinate set to 1.

    With T=S+V, expanded coefficient multipliers at weight w are
      D1:  4(i-j) - 4w T
      D2:  2w+4(i+j) - 12(i-j)T + 6w T^2
      f2:  2 + 4(S-V) - 2 T^2.
    Store constant and linear coefficients in w separately.
    """
    N = len(monomials)
    maps = [nmod_mat(N, N, PRIME) for _ in range(5)]
    index = {m: i for i, m in enumerate(monomials)}
    for r, (i, j) in enumerate(monomials):
        z = i-j
        shifts = {
            (0, 0): (4*z, 0, 4*(i+j), 2, 2),
            (1, 0): (0, -4, -12*z, 0, 4),
            (0, 1): (0, -4, -12*z, 0, -4),
            (2, 0): (0, 0, 0, 6, -2),
            (1, 1): (0, 0, 0, 12, -4),
            (0, 2): (0, 0, 0, 6, -2),
        }
        for (s, v), vals in shifts.items():
            if i+s <= p and j+v <= p:
                col = index[i+s, j+v]
                for matrix, a in zip(maps, vals):
                    if a:
                        matrix[r, col] = a % PRIME
    return maps


def compute(p, actual):
    # Order the columns by total internal degree, then by exponent of S.
    monomials = [(i, n-i) for n in range(2*p+1)
                 for i in range(max(0, n-p), min(n, p)+1)]
    N = len(monomials)
    seed = [actual[i, j]*p**(i+j)*factorial(p-i)*factorial(p-j)*(-1)**j % PRIME
            for i, j in monomials]
    assert seed[0] != 0
    a, b, c, d, f = transfers(p, monomials)
    current = nmod_mat(1, N, seed, PRIME)
    previous = None
    ranks = [1]
    for j in range(1, 2*p+1):
        w = 4*p+5+j
        sources = [current*(a+(w-1)*b)]
        if previous is not None:
            sources += [previous*(c+(w-2)*d), previous*f]
        rows = sum(z.nrows() for z in sources)
        entries = [v for z in sources for v in z.entries()]
        echelon, rank = nmod_mat(rows, N, entries, PRIME).rref()
        previous, current = current, nmod_mat(rank, N, echelon.entries()[:rank*N], PRIME)
        ranks.append(rank)
    assert ranks == prediction(p), (p, ranks, prediction(p))
    return ranks


def main():
    assert all(PRIME % z for z in range(2, 32))
    pair = LIB["block_totals"](2)
    totals = LIB["block_totals"](3)
    weights = orbits = seeds = 0
    for p in range(2, 21):
        totals = LIB["tensor"](totals, pair)
        if p < 3:
            continue
        actual, size = from_orbits(p, totals)
        ranks = compute(p, actual)
        print("p", p, "ranks", *ranks, flush=True)
        weights += len(ranks)
        orbits += size
        seeds += len(actual)
    print("Prime", PRIME, "cases 18 orbits", orbits,
          "seed coefficients", seeds, "weights", weights)


if __name__ == "__main__":
    main()
