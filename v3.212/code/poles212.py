"""Check (27) against (28), (31) and (32) in Z[c] after clearing denominators.

This supplementary check uses formal multipliers of a specified budget u.
It shares no matrix builder with the determinant checks. The left side uses
all labelled splits, the right side only the exceptional ones.
"""
from collections import Counter
from itertools import product
from math import prod, factorial, comb
from pathlib import Path
from runpy import run_path

run_path(str(Path(__file__).resolve().with_name("limit.py")))
from flint import fmpz_poly as Poly

c = Poly([0, 1])
BLOCKS = {"O": ((4,), (2, 2)), "D": ((3, 3), (2, 2, 2)),
          "U": ((5,), (2, 3)), "V": ((6,), (3, 3)), "W": ((6,), (2, 4)),
          "X": ((7,), (2, 5)), "Y": ((7,), (3, 4))}
TAILS = ((), (3,), (4,), (3, 3), (5,), (3, 4), (6,), (4, 4), (3, 3, 3),
         (7,), (4, 5), (3, 3, 4))


def falling(a, n):
    assert n >= 0
    return prod(a-i for i in range(n))


def patterns(word, fixed):
    for bits in product((0, 1), repeat=len(word)):
        parts = fixed + tuple(i for t, b in zip(word, bits) for i in BLOCKS[t][b])
        yield sum(bits), Counter(parts)


def signed_numerator(N, word, fixed, j, m, x):
    # The common denominator contains every linear factor in (27) once.
    common = prod(x-r for r in range(-j, N+1))
    raw = Poly([])
    for z, d in patterns(word+"O"*(N-len(word)), fixed):
        h = prod(falling(d[i], b) for i, b in m.items())
        if h:
            denom = prod(x-z+r for r in range(j+1))
            quotient, rem = divmod(common, denom)
            assert not rem
            raw += (-1)**z*h*quotient
    return raw, common


def continued(N, word, fixed, j, a, x, f, u, J, K):
    L = len(word)
    out = Poly([])
    for l, b in patterns(word, fixed):
        m0 = 2*(f+l)-b[2]
        assert b[3] <= m0 <= u
        for r in range(j+1):
            z = x+r
            weight = falling(z, l)*falling(N-z, L-l)
            coeff = prod(falling(b[i]+(N-L-z+l if i == 4 else 0), h)
                         for i, h in Counter(a).items())
            if not coeff:
                continue
            first = falling(2*c+2*r-m0, u+2*r-m0)
            second = falling(2*c-N+K, K+m0+j-len(a)-2*r)
            pole = (-1)**r*comb(j, r)*falling(x-N+r-1, r)*falling(x+J, J-r)
            out += pole*weight*coeff*first*second
    return out


def check(N, word, fixed, total):
    L = len(word)
    f = len(fixed)+word.count("D")
    x = c-f
    u = sum(fixed)+sum(sum(BLOCKS[w][0])-4 for w in word)
    J = K = u//2
    for j in range(J+1):
        for a in TAILS:
            if len(a) > N+j or 2*j+sum(i-2 for i in a) > u:
                continue
            m = Counter(a+(2,)*(N+j-len(a)))
            raw, common = signed_numerator(N, word, fixed, j, m, x)
            scale = falling(N, L)*falling(x+J, J)*falling(2*c-N+K, K)*falling(2*c, u)
            num = raw*falling(x, N+1)*factorial(j)*scale
            den = common*(-1)**N*factorial(N)*falling(2*c, N)
            value = continued(N, word, fixed, j, a, x, f, u, J, K)
            assert den and value*den == num, (N, word, fixed, j, a)
            total["entries"] += 1
            if value:
                total["nonzero"] += 1
                total["j>N"] += int(j > N)
                total["L=N"] += int(L == N)
                total["both"] += int(j > N and L == N)


def main():
    print("N settings entries nonzero nonzero_j>N nonzero_L=N nonzero_both")
    totals = Counter()
    keys = ("settings", "entries", "nonzero", "j>N", "L=N", "both")
    for N in range(1, 5):
        counts = Counter()
        for word in ("", "D", "U", "V", "W", "X", "Y", "DD", "DU", "XX", "UUY", "UVV", "DVXY"):
            if len(word) > N:
                continue
            for fixed in ((), (2, 2, 2), (3,), (4,)):
                check(N, word, fixed, counts)
                counts["settings"] += 1
        totals.update(counts)
        print(N, *(counts[k] for k in keys))
    assert tuple(totals[k] for k in keys) == (168, 4524, 2355, 122, 574, 77)
    print("Totals", *(totals[k] for k in keys))
    print("All cleared identities agree in Z[c].")


if __name__ == "__main__":
    main()
