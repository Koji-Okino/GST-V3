"""Auxiliary check of (36)-(40) before conjugation, using S=X,V=-Y.

Transfer matrices adapted from [1], second214.py. Coefficients are
formed by expanding (38) over Z and scaling the vector by (p!)^2.
The factor 4 in the first operation is retained. No identities from
the formal pair or the determinant calculations are used.
"""
from collections import defaultdict
from math import factorial
from pathlib import Path
from runpy import run_path

run_path(str(Path(__file__).resolve().with_name("limit.py")))

from flint import nmod_mat
PRIME = 1009


def raw(p):
    result = {(0, 0): 1}
    for k in range(p):
        a, b = (4, 12) if k else (9, 72)
        updated = defaultdict(int)
        for (i, j), coeff in result.items():
            updated[i, j] += coeff
            updated[i+1, j] += a*coeff
            updated[i, j+1] += a*coeff
            updated[i+1, j+1] += b*coeff
        result = updated
    assert len(result) == (p+1)**2
    return result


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


if __name__ == "__main__":
    assert all(PRIME % z for z in range(2, 32))
    count = pivots = 0
    for p in range(3, 23):
        ranks = compute(p, raw(p))
        print("p", p, "ranks", *ranks, flush=True)
        count += len(ranks)
        pivots += sum(ranks)
    print("PASS prime", PRIME, "cases 20 weights", count, "pivots", pivots)
