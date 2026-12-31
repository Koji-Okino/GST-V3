"""Mixed multiplier ranks. Exact polynomial and finite valuation checks."""
from math import gcd, prod
from pathlib import Path
from runpy import run_path

run_path(str(Path(__file__).resolve().with_name("limit.py")))

from flint import fmpz_mpoly_ctx, fmpq, fmpq_mat

H,I,X=fmpz_mpoly_ctx.get(("H","I","x")).gens()


def scalar(n,p):
    """Return 2^(2n-1) times the polynomial, leaving H and i formal."""
    a=H-n
    b=2-p
    # At level r keep 2^(r-1) (a)_(r+j) times each basis coefficient.
    v=[a+1,-2*(a+1)]
    for r in range(1,n):
        u=[0]*(r+2)
        lam=X+b+r-1
        for j,t in enumerate(v):
            u[j]+=t*(2*(lam+j)+a)
            u[j+1]+=t*2*(a+r+j+1)*(r-j-2*lam)
        v=u
    B=2*X+b
    C=X+H+I+1
    acc=0
    tail=1
    for j in reversed(range(n+1)):
        if j<n:
            tail=tail*(B+j)*(H+j+1)
        acc=acc*(C+j)+tail*v[j]
    q,r=divmod(acc,(a+1)*(a+2*n-1))
    assert not r
    return q


def factors(a):
    for ell in range(3,a.bit_length()*2+4,2):
        if a%ell==0:
            w=0
            while a%ell==0:
                w+=1
                a//=ell
            yield ell,w
    assert a==1


coefficients=run_path(str(Path(__file__).resolve().with_name("mixed_bound.py")))["coefficients"]
cnt=0
for n in (27,39,43):
    w=max(v for _,v in factors(prod(range(1,2*n-2,2))))
    for p in (n,n-1):
        f=scalar(n,p).to_dict()
        g={(h+2*n-1-k,h,j):int(v) for (h,j,k),v in f.items() if h+2*n-1-k<=w}
        assert g==coefficients(n,p,w)
        print(n,p,len(f),len(g))
        cnt+=len(g)
assert cnt==6612
print('Six full expansions match through the cutoff:',cnt)
