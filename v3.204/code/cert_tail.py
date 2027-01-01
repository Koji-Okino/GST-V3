"""Second construction of the eleven certificates in (39)-(43).

Use scaled, shifted roots for moments and solve the inverse translation
system for the centered tails. Evaluate the determinants using the
division-free Berkowitz recursion. The row and column choices and (40)
are shared with the original proof. No other certificate is imported.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))

from functools import cache
from itertools import combinations_with_replacement, product
from math import comb, prod
from flint import fmpz_mpoly_ctx

ring = fmpz_mpoly_ctx.get(("a","h","y","v"))
a,h,y,v = ring.gens()
X = a+v
one,zero = a**0, a*0


@cache
def moment(i):
    # Scaled shifted pair hu-X, hw-X has sum S and product D at u+w=1.
    S,D = h-2*X, h*h*y-h*X+X**2
    pair = sum(i*comb(i-j,j)//(i-j) * S**(i-2*j)*(-D)**j
               for j in range(i//2+1))
    value = a*pair + (h*v-X)**i + (h-2*a-1)*(-X)**i
    q,r = divmod(value,h)
    assert not r
    return q


@cache
def label(b,j):
    """Sum products along all paths from initial label b to j in (40)."""
    acc = zero
    for length in range(j-b+1):
        for steps in product((1,2),repeat=length):
            if sum(steps) != j-b or (b == 0 and steps[:1] == (1,)):
                continue
            k,term = b,one
            for d in steps:
                k += d
                if d == 1:
                    term *= h*(h+k-1-a)
                else:
                    term *= h*h*(h+k-1)*(2*a-h-k+2)*y
            acc += term
    return acc


@cache
def shifted(b,j):
    # Express the raw coefficient as a positive translation of the
    # centered coefficients. Its diagonal entry is 1.
    raw = label(b,j)-v*h*(h+j)*label(b,j-1)
    for l in range(1,j):
        raw -= (comb(j-1,l-1) * X**(j-l) * prod(h+i for i in range(l+1,j+1))
                * shifted(b,l))
    return raw


def partitions(n):
    return sorted(p for d in range(n//2+1)
                  for p in combinations_with_replacement(range(2,n+1),d)
                  if sum(p) == n)


def matrix(s):
    cols = [(b,t,0) for b in (0,1) for t in reversed(range(1,1+(s-b)//2))]
    cols += {1:[(1,0,0)],5:[(0,1,2)],6:[(0,2,2),(0,1,2)],
             7:[(0,2,2),(0,1,2),(1,2,2),(0,2,3),(0,1,4)]}.get(s,[])
    rows = []
    for j in range(1,s+1):
        for parts in partitions(s-j):
            entries = {}
            for b in (0,1):
                f = shifted(b,j)*prod(moment(i) for i in parts)
                for (r,t,d,l),c in f.terms():
                    entries.setdefault((b,d,l),{})[r,t,0,0] = c
            rows.append([ring.from_dict(entries.get(col,{})) for col in cols])
    assert len(rows) == len(cols)
    return rows,cols


def dot(v,w):
    return sum(a*b for a,b in zip(v,w))


def characteristic(B):
    """Coefficients of det(zI-B), in decreasing powers of z."""
    if not B:
        return [one]
    R = B[0][1:]
    C = [row[0] for row in B[1:]]
    D = [row[1:] for row in B[1:]]
    p = characteristic(D)
    # First column of the lower triangular Toeplitz factor.
    t = [one,-B[0][0]]
    for i in range(len(D)):
        t.append(-dot(R,C))
        if i+1 < len(D):
            C = [dot(row,C) for row in D]
    return [dot(t[i::-1],p) for i in range(len(B)+1)]


# For each (s, size) specify the minimum M, signed constant and exponents
# of a, (a-1), (h+i)_{i>=0}, (ia-h)_{i>=1}, (ia-h+1) and (ia-h+2).
TABLE = {
 (1,1): (5,1,0,0,(),(),(),()),
 (2,1): (5,1,0,0,(2,1),(0,1),(),()),
 (3,2): (5,-2,1,0,(3,1,1),(0,1,1),(),()),
 (4,3): (5,-3,2,0,(6,2,1,1),(0,3,1,1),(),()),
 (5,5): (6,-8,4,0,(12,3,2,1,1),(1,3,2,1,1),(0,0,1),()),
 (5,4): (5,-8,5,0,(8,2,1),(1,4,2),(),()),
 (6,7): (7,10,6,0,(21,5,3,2,1,1),(1,5,3,3,1,1),(0,1,1),()),
 (6,6): (5,-30,7,0,(17,4,2,1),(1,6,3,2),(0,1),()),
 (7,11): (8,72,10,1,(40,7,5,3,2,1,1),(2,5,3,3,2,1,1),(0,2,3,1),(0,0,1)),
 (7,10): (6,144,12,0,(34,6,4,2,1),(2,6,4,3,2),(0,2,2),(0,0,1)),
 (7,8): (5,48,12,0,(24,5,3,1),(4,8,4,2),(1,0,1),())
}


def main():
    for s in range(1,8):
        B,cols = matrix(s)
        for (j,n),(m,c,d,e,H,A,U,V) in TABLE.items():
            if s != j:
                continue
            assert len(A) < m and max(len(U),len(V)) <= 4
            assert all(l <= m-2 for b,t,l in cols[:n])
            rows = (0,1,2,4,5,6,7,8) if (s,n) == (7,8) else range(n)
            sub = [B[i][:n] for i in rows]
            expected = c*a**d*(a-1)**e*prod((h+i)**r for i,r in enumerate(H))
            for k,exponents in enumerate([A,U,V]):
                expected *= prod((i*a-h+k)**r for i,r in enumerate(exponents,1))
            assert expected and expected == (-1)**n*characteristic(sub)[-1]
            print("s",s,"size",n,"signed constant",c)
    print("All eleven signed products verified by inverse translation and Berkowitz recursion.")


if __name__ == "__main__":
    main()
