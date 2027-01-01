"""Alternate verification of the selected minors and their nonvanishing.

Use binomial products, Bareiss on square submatrices and an explicit
dominance bound on the reversed determinant. Pivot selection is shared.
The upper rank bound from the full matrix is checked in top204.py.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))

from math import factorial, gcd, prod
from functools import cache, reduce

from flint import fmpz_mpoly_ctx, fmpz_poly, nmod_mat
from sympy.utilities.iterables import partitions

R = fmpz_mpoly_ctx.get(("t","z","v"))
t,z,v = R.gens()
one = t**0
prime = 1000003


@cache
def tuples(k,least,most):
    return sorted(tuple(sorted(j for j,m in p.items() for _ in range(m)))
                  for p in partitions(k) if all(least<=j<=most for j in p))


def falling(x,j):
    return prod((x-i for i in range(j)),start=one)


def all_rows(side,s,K):
    a,b = (one,t) if side=="M" else (t,one)
    mu = 2*a+b*v
    P = {j:a*((s-mu+s*z)**j+(s-mu-s*z)**j)+b*(s*v-mu)**j
         +(s-2*a-b)*(-mu)**j for j in range(2,s+1)}
    raw = {j:a*((1+z)**j+(1-z)**j)+b*v**j for j in range(1,K+1)}
    # Appended tail via ((1-u)^2-z^2 u^2)^a (1-vu)^b.
    corr = {}
    if side=="H":
        for j in range(s+1,K+1):
            corr[j] = sum((-1)**(j-l) * (factorial(j)//factorial(l)//factorial(m)
                         //factorial(j-2*l-m)) * falling(a,l)*falling(2*a-2*l,j-2*l-m)
                         *falling(b,m)*z**(2*l)*v**m
                         for l in range(j//2+1) for m in (0,1) if 2*l+m<=j)
    for k in range(K+1):
        if k==1:
            continue
        rows = [prod((P[j] for j in p),start=one) for p in tuples(k,2,s)]
        rows += [h*prod((raw[j] for j in p),start=one)
                 for i,h in corr.items() if i<=k for p in tuples(k-i,1,K)]
        columns = [(l,m) for l in range(k//2,-1,-1) for m in range(k-2*l+1)
                   if side=="H" or m<=s-2]
        data = []
        for f in rows:
            row = {u:fmpz_poly() for u in columns}
            for (h,j,m),q in f.to_dict().items():
                assert j%2==0
                if (j//2,m) in row:
                    row[j//2,m][h] = q
            data.append(list(row.values()))
        yield k,data


def pivots(A):
    B,r = nmod_mat(A,prime).rref()
    return [next(j for j in range(B.ncols()) if B[i,j]) for i in range(r)]


def bareiss(A):
    ev = [[int(v(23)%prime) for v in row] for row in A]
    I,J = pivots([list(u) for u in zip(*ev)]),pivots(ev)
    r = len(I)
    assert r==len(J)
    B = [[A[i][j] for j in J] for i in I]
    # Clear common row and column factors before exact polynomial elimination.
    # They are restored in the selected determinant.
    unit = fmpz_poly([1])
    factor = unit
    for _ in range(2):
        for h,row in enumerate(B):
            content = reduce(lambda x,y:x.gcd(y),row)
            if content and content!=unit:
                B[h] = [v/content for v in row]
                factor = factor*content
        B = [list(col) for col in zip(*B)]
    prev,sgn = unit,1
    for i in range(r):
        j = next(h for h in range(i,r) if B[h][i])
        if i!=j:
            sgn = -sgn
            B[i],B[j]=B[j],B[i]
        for h in range(i+1,r):
            for l in range(i+1,r):
                num = B[h][l]*B[i][i]-B[h][i]*B[i][l]
                B[h][l] = num//prev
                assert B[h][l]*prev==num
        prev = B[i][i]
    return r,sgn*prev*factor


def bound(f,s):
    assert f
    d = f.degree()
    coeff = [f[i]*s**i for i in range(d+1)]
    while not coeff[0]:
        coeff.pop(0)
    # The reversed polynomial vanishes at N>0 iff f(s/N)=0.
    # If diff(N)>0, its leading term dominates the sum of absolute
    # lower terms at every integer >= N by division by the highest power.
    diff = fmpz_poly([-abs(v) for v in reversed(coeff[1:])]+[abs(coeff[0])])
    N = 16
    while diff(N)<=0:
        N *= 2
    return N,fmpz_poly(coeff[::-1])


def verify(side,s,minors):
    K = 16 if (side,s)==("M",5) else 13
    maxN = tests = 0
    assert len(minors)==K
    for (k,A),(j,r,f) in zip(all_rows(side,s,K),minors,strict=True):
        rank,det = bareiss(A)
        assert (k,rank,det)==(j,r,f),(side,s,k)
        Nmax,poly = bound(det,s)
        maxN = max(maxN,Nmax)
        for N in range(K,Nmax):
            M,H = (s,N) if side=="M" else (N,s)
            if gcd(M,H)==1 and M*H-2*M-3*H > max(M,H):
                assert poly(N)
                tests += 1
    print("Binomial rows and Bareiss",side,s,"minors",K,"bound",maxN,"tests",tests,flush=True)


if __name__=="__main__":
    top = run_path(str(Path(__file__).resolve().with_name("top204.py")))
    top["main"]()
