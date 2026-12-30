"""Ranks from the top-weight pairing, without division by Laurent relations.

By [3, (5)--(9)], L has multiplication radical I and L(M_1^r) != 0.
Normalize this last value to one. Apply (6) to M_1 times the remaining
factors, transferring all differentiated copies of M_1 to the left.
Every recursive call increases the number of ones. Both lists of test
monomials span because M_1,...,M_e generate R. The final weight r+1
has no complementary factor. This test shares the residue theorem.
"""
from pathlib import Path
from runpy import run_path
from functools import cache
from itertools import combinations
from flint import fmpq, fmpq_mat
here=Path(__file__).resolve().parent
run_path(str(here/'limit.py'))
samples=run_path(str(here/'mixed189.py'))['cases']

@cache
def parts(w,d):
    if w==0: return [()]
    return [(k,)+rest for k in range(min(d,w),0,-1) for rest in parts(w-k,k)]

def check(H,M,i):
    e=min(H,M)
    r=i*H+M
    @cache
    def value(a):
        if not a or a[0]==1: return fmpq(1)
        j=a[0]-1
        b=a[1:]
        def get(t): return value(tuple(sorted(t,reverse=True)))
        total=(H*M+r-j*(H+M))*get(b+(1,j))
        for k in range(1,j):
            total+=H*M*get(b+(1,k,j-k))
        for t,k in enumerate(b):
            if k==1: break
            total-=k*get(b[:t]+b[t+1:]+(1,k+j))
        return total/(1+b.count(1))
    expected=[0]*(r+2)
    for h,shifts in [(H,(0,M)),(H-1,range(i+1,M))]:
        for c in combinations(range(h+i),i):
            w=sum(c)-i*(i-1)//2
            for b in shifts: expected[w+b]+=1
    got=[]
    for j in range(r+2):
        b=parts(r-j,e)
        if not b:
            got.append(0)
            continue
        mat=[[value(tuple(sorted(x+y,reverse=True))) for y in b] for x in parts(j,e)]
        got.append(fmpq_mat(mat).rank())
    assert got==expected, (H,M,i,got,expected)
    print(H,M,i,r,len(got),sum(got))
    value.cache_clear()
    return len(got)
print("H M i r weights dimension")
total=sum(check(*case) for case in samples)
assert (len(samples),total)==(15,401)
print("15 quotients, 401 weight ranks by rational residue pairing OK")
