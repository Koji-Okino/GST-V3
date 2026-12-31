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
        # With p_j = X^(1-j) M_j, the column of v3.184 (34) becomes X^|lambda|.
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
from math import gcd
def examples():
    for e,m,q,r,i,j,k in read("data/pairing184.log"):
        assert r==e*m-e-m-q==i*e+j*m and k==(i+1)*(j+1)
        yield e,m,q,1,i+1,j+1,k
    for e in range(4,17):
        for m in range(e+1,25):
            d=gcd(e,m)
            if d<2: continue
            a,b=e//d,m//d
            for A in range(1,b):
                for B in range(1,a):
                    q=d*(a*b-A*a-B*b)
                    k=A*B+(d-1)*min(a*A,b*B)
                    if q>0 and k<=10:
                        yield e,m,q,d,A,B,k
print("e m q d A B k XY size_before rank_before extra_before size_at rank_at extra_at")
counts=[0,0]
singular=[0,0]
for e,m,q,d,A,B,k in examples():
    a,b=e//d,m//d
    assert q==d*(a*b-A*a-B*b)
    r=d*((d-1)*a*b+(A-1)*a+(B-1)*b)
    assert r==e*m-e-m-q
    v=pair(e,m,r,k)
    counts[d>1]+=1
    singular[d>1]+=v[0]>v[1]
    print(e,m,q,d,A,B,k,r,*v)
print("Coprime, noncoprime:",*counts)
print("Singular before minimum:",*singular)
print("All adjacent rank increments agree for both evaluation conventions")
