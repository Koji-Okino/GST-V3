"""Signed polynomial certificates for centered H-tail products.

Parameters a=H/M and h=H are formal. Use z=u+w, y=uw and set z=1
only on homogeneous coefficient pairs, with the power of z implicit.
The binary coefficients g_0,g_1 remain independent labels in this step.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))

from functools import cache
from math import comb, prod
from flint import fmpz_mpoly_ctx

R = fmpz_mpoly_ctx.get(("a", "h", "y", "v"))
a, h, y, v = R.gens()
X = a + v  # h times the mean after z=1
D = fmpz_mpoly_ctx.get(("a", "h"))
A, H = D.gens()


def parts(n, start=2):
    if not n:
        yield ()
    for i in range(start, n+1):
        for rest in parts(n-i, i):
            yield (i,) + rest


@cache
def pair(k):
    """u^k+w^k at u+w=1."""
    if k <= 1:
        return 2-k
    return pair(k-1) - y*pair(k-2)


@cache
def center(k):
    """h^k times the centered moment with zeroth raw moment one."""
    return (-X)**k + sum(comb(k,i)*(-X)**(k-i)*h**(i-1)*(a*pair(i)+v**i)
                         for i in range(1,k+1))


@cache
def binary(l, b):
    """Coefficient on g_b in g_l, with g_l=h^l(h+1)_l [t^(h+l)](1-t+yt^2)^a."""
    if l <= 1:
        return a**0 if l == b else a*0
    return (h*(h+l-1-a)*binary(l-1,b)
            + h*h*(h+l-1)*(2*a-h-l+2)*y*binary(l-2,b))


@cache
def tail(j, b):
    """Coefficient on g_b after multiplying the centered tail by h^j(h+1)_j."""
    return sum((-1)**(j-l)*comb(j-1,l-1)*X**(j-l)*prod(h+i for i in range(l+1,j+1))
               * (binary(l,b) - v*h*(h+l)*binary(l-1,b))
               for l in range(1,j+1))


def matrix(s):
    # Row (j,lambda), column (b,t,l) for [g_b y^t v^l].
    rows = [(j,p) for j in range(1,s+1) for p in parts(s-j)]
    cols = [(b,t,0) for b in (0,1) for t in range((s-b)//2,0,-1)]
    cols.extend({
        1: [(1,0,0)],
        5: [(0,1,2)],
        6: [(0,2,2),(0,1,2)],
        7: [(0,2,2),(0,1,2),(1,2,2),(0,2,3),(0,1,4)]
    }.get(s, []))
    assert len(rows) == len(cols) == (1,1,2,3,5,7,11)[s-1]
    assert all(b+2*t+l <= s for b,t,l in cols)
    entries = []
    for j,p in rows:
        r = {}
        for b in (0,1):
            f = tail(j,b) * prod(center(d) for d in p)
            for (i,k,t,l), c in f.terms():
                r.setdefault((b,t,l), {})[i,k] = c
        entries.append([D.from_dict(r.get(col, {})) for col in cols])
    return entries, cols


def determinant(mat):
    """Fraction-free elimination with checked exact divisions and sign."""
    n = len(mat)
    prev, sign = A**0, 1
    for j in range(n):
        r = next(i for i in range(j,n) if mat[i][j])
        if r != j:
            sign = -sign
            mat[r],mat[j] = mat[j],mat[r]
        for i in range(j+1,n):
            for l in range(j+1,n):
                z = mat[i][l]*mat[j][j] - mat[i][j]*mat[j][l]
                mat[i][l] = z // prev
                assert mat[i][l]*prev == z
        prev = mat[j][j]
    return sign*prev


def check(s, mat, cols, ids, min_m):
    n = len(ids)
    assert max(l for b,t,l in cols[:n]) <= min_m-2
    z = determinant([mat[i][:n] for i in ids])
    # These explicit factors are nonzero for coprime M,H with M>=min_m
    # and H>=7. In particular t*a-h+u=0 would force H to divide u.
    factors = [A, H, A-1] + [H+j for j in range(1,7)]
    factors += [t*A-H for t in range(1,min_m)]
    factors += [t*A-H+u for u in (1,2) for t in range(1,5)]
    rem = z
    powers = []
    assert z
    for f in factors:
        k = 0
        while True:
            q, r = divmod(rem, f)
            if r:
                break
            rem = q
            k += 1
        if k:
            powers.append((f,k))
    assert rem.is_constant() and rem
    assert rem * prod(f**k for f,k in powers) == z
    print(s, n, min_m, rem, *(f"({f})^{k}" for f,k in powers))


def main():
    print("s rank min_M signed_constant factors")
    for s in range(1,8):
        mat, cols = matrix(s)
        n = len(mat)
        check(s, mat, cols, range(n), max(5,s+1))
        if s >= 5:
            check(s, mat, cols, range(n-1), 6 if s == 7 else 5)
        if s == 7:
            check(s, mat, cols, [0,1,2,4,5,6,7,8], 5)
    print("11 signed determinant identities verified over Z[a,h].")


if __name__ == "__main__":
    main()
