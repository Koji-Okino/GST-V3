"""Signed minors for the centered restriction. Exact bivariate elimination."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from math import comb, prod
from functools import cache
from flint import fmpz_mpoly_ctx

ROWS = {8:list(range(7)), 9:list(range(8)), 10:list(range(12)),
        11:[*range(12),13], 12:list(range(16))}
EXP = {
8:  (7,5,5,3,1,1,1,0,1,0,0,0,3,2,0),
9:  (8,6,6,4,1,1,2,1,1,0,1,0,4,3,1),
10: (11,11,7,9,1,1,2,2,2,2,0,0,5,5,1),
11: (13,13,8,10,1,1,3,3,2,2,1,1,6,6,2),
12: (20,20,11,13,3,3,4,4,2,2,0,0,7,7,2),
}

def goal(k,a,b):
    s = a+b
    factors = (a,b,s-1,a-b,a-1,b-1,2*a-1,2*b-1,3*a-1,3*b-1,
               4*a-1,4*b-1,2*a+b-1,a+2*b-1,2*s-1)
    g = prod(f**j for f,j in zip(factors,EXP[k],strict=True))*(2*a-b)*(3*a+b-1)
    if k==8:
        return -4*g*(a-3*b)
    if k==9:
        return -g*(2*a-7*b)
    g *= (a-2*b)*(a+3*b-1)
    if k==10:
        return -32*g*(a-4*b)
    if k==11:
        return 2*g*(2*a-9*b)*(14*a*b*s-4*s**2-16*a*b+5*s-1)
    assert k==12
    return -256*g*(a-5*b)*s*(84*a*a*b*b-43*a*b*s+s**2+21*a*b-s)

def parts(k, i=2):
    if not k:
        yield ()
    for l in range(i, k+1):
        for p in parts(k-l, l):
            yield (l,)+p


R = fmpz_mpoly_ctx.get(('a','b'))
a,b = R.gens()
one = a**0


@cache
def power(j, t):
    """Formula (23), ordered by increasing first exponent."""
    A,B = [(a,b), (a,a), (b,b)][t]
    return [comb(j,v) * (A*(1-A)**v*(-B)**(j-v)
                         + B*(-A)**v*(1-B)**(j-v)
                         + (1-A-B)*(-A)**v*(-B)**(j-v))
            for v in range(j+1)]


@cache
def row(p, t):
    if not p:
        return [one]
    x = row(p[1:],t)
    y = power(p[0],t)
    z = [0*one]*(len(x)+len(y)-1)
    for i,c in enumerate(x):
        for j,d in enumerate(y):
            z[i+j] = z[i+j]+c*d
    return z


def matrix(k, md):
    ps = list(parts(k))
    cc = [[0,*range(2,k-2),k]] + [list(range(4,k//2+1))]*(md-1)
    return [[row(p,t)[j] for t,z in enumerate(cc) for j in z] for p in ps]


def solve(k):
    full = matrix(k,2 if k<10 else 3)
    mat = [full[j] for j in ROWS[k]]
    n=len(mat)
    assert all(len(r)==n for r in mat)
    sign=1
    denom=one
    for j in range(n):
        h=next(i for i in range(j,n) if mat[i][j])
        if h!=j:
            mat[j],mat[h]=mat[h],mat[j]
            sign*=-1
        for i in range(j+1,n):
            for l in range(j+1,n):
                z=mat[i][l]*mat[j][j]-mat[i][j]*mat[j][l]
                mat[i][l]=z/denom
                assert mat[i][l]*denom==z
        denom=mat[j][j]
    target=goal(k,a,b)
    assert sign*denom == target and target
    assert max(sum(t) for t in target.monoms()) <= k*n
    print("Exact polynomial",k,n,len(target.monoms()),flush=True)


if __name__=="__main__":
    for k in ROWS:
        solve(k)
