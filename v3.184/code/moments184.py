"""Exact tests of the two adjacent moment matrices. No quotient ring reduction."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name('limit.py')))
from functools import cache
from math import isqrt
from flint import fmpz_mat

@cache
def parts(n, low=1):
    if n == 0:
        return [()]
    return [(i,)+p for i in range(low,n+1) for p in parts(n-i,i)]


def pair(e,m,r,k):
    N, s = e*m, e+m
    @cache
    def F(w):
        if not w:
            return 1
        j, B = w[0]-1, w[1:]
        if j == 0:
            return (r-sum(B))*F(B)
        def add(z):
            return F(tuple(sorted(z)))
        return ((N+r-j*s)*add(B+(j,)) + N*sum(add(B+(i,j-i)) for i in range(1,j))
                -sum(i*add(B[:d]+B[d+1:]+(i+j,)) for d,i in enumerate(B)))
    P = [p for i in range(k+1) for p in parts(i)]
    A = [[F(tuple(sorted(p+q))) for p in P] for q in P]
    ranks=[]
    for n in [k-1,k]:
        l=sum(sum(p)<=n for p in P)
        rows=[x[:l] for x in A[:l]]
        h=fmpz_mat(rows).rank()
        extra=fmpz_mat(rows+[[1]*l]).rank()-h
        assert extra == int(n==k)
        # With p_j = X^(1-j) M_j, the column (34) becomes X^|lambda|.
        # The matrix is rational. When X is irrational, membership of that
        # vector is equivalent to membership of both rational components.
        root = isqrt(N)
        if root**2 == N:
            components = [[root**sum(p) for p in P[:l]]]
        else:
            components = [[N**(sum(p)//2) if sum(p)%2 == parity else 0
                           for p in P[:l]] for parity in (0, 1)]
        direct = int(fmpz_mat(rows + components).rank() > h)
        assert direct == extra
        ranks.extend([l,h,extra])
    F.cache_clear()
    return ranks

base=Path(__file__).resolve().parents[1]
def read(path):
    return [tuple(map(int,s.split())) for s in (base/path).read_text().splitlines() if s[0].isdigit()]
previous=read("data/pairing183.log")
current=read("results/pairing184.log")
assert len(previous)==130 and current[-130:]==previous
print("e m q k size_before rank_before extra_before size_at rank_at extra_at")
singular=0
for e,m,q,r,a,b,k in current:
    assert e*m-e-m-q==r==a*e+b*m and k==(a+1)*(b+1)
    v=pair(e,m,r,k)
    singular+=v[0]>v[1]
    print(e,m,q,k,*v)
print("Adjacent ranks verified:",len(current),"Singular before minimum:",singular)
print("Evaluation at M_j = 1 and column (34):",2*len(current),"equal rank increments")
