"""Verify the top coefficients directly from (38) and (42).

Newton differences of F(-j/2) give the coefficients of (2x)_r.
Integrate the binomial expansion of the kernel in (38) and average
s^j (1-s)^(N-r-j) with the beta density. Separately, expand (42)
before the cancellations in (43)-(44), using z=1/c and truncation.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from flint import fmpq as Q, fmpq_poly as Poly
from math import factorial as fac, comb as C, prod

def rising(x,n):
    return prod((x+j for j in range(n)),start=1)

def check(n,eps,H,i,t):
    p=n-eps
    a=H-n
    c=Poly([0,1])
    B=2*c+2-p
    W=c+H+i+1
    dN=rising(a,2*n+1)//((a+1)*(a+2*n-1))
    vals=[(1-j)*rising(c+2-p-Q(j,2),n-1) for j in range(n+1)]
    total=Poly([])
    Cs=[rising(W,j) for j in range(n+1)]
    Bs=[rising(B-W,j) for j in range(n+1)]
    for r in range(n+1):
        fr=vals[0]*Q((-1)**r,fac(r))
        vals=[v-u for u,v in zip(vals,vals[1:])]
        jr=sum(Q((-1)**j*C(n-r,j),rising(a+r+j,n-r+1))*Cs[j]*Bs[n-r-j] for j in range(n-r+1))
        total+=fr*jr*rising(B+n-r,r)
    T=total*Q(dN,2**n)
    assert T.degree()==2*n-1 and T[2*n-1]==prod(range(1,2*n-2,2))
    assert all(a.denominator==1 for a in T)
    # reverse coefficients via Eq.42 directly, without Vandermonde (43) or (44)
    z=c
    def rr(w,L):
        return prod((Poly([1,w+j]) for j in range(L)),start=Poly([1])) % (z**t)
    def reciprocal(P):
        v=Poly([1])
        k=1
        while k<t:
            k*=2
            v=(v*(2-P*v)) % (z**k)
        return v
    m=H+p+2*i
    beta=2-p
    E=-p+(n-H)//2
    K=-p-H-i+Q(3,2)
    U=prod(Poly([1,Q(beta+j,2)]) for j in range(n))
    U=U*prod(Poly([1,Q(beta-H-m+j,2)]) for j in range(H+m))*reciprocal(rr(1-p-H-i,H+m)) % (z**t)
    Z=Poly([])
    for k in range(t):
        v=n-k
        I=Q(fac(a-1)*fac(2*v),fac(a+2*v)) + Q(2*v*fac(a)*fac(2*v-2),fac(a+2*v-1))
        for j in range(t-k):
            inner=Poly([])
            for r in range(k+1):
                h=n-1-k+r
                part=rr(E+r-h+1,h)*reciprocal(rr(K,j+r))*Q((-1)**r*C(k,r),fac(h))*rising(Q(1,2),j+r)
                inner+=part
            Z += z**(j+k)*I*C(n,k)*C(m,2*j)*inner
    assert (U*Z*Q(dN,2**n*n)) % (z**t) == Poly([T[2*n-1-r] for r in range(t)])

tests=[(n,eps,H,i,n) for n in range(2,17) for eps in range(2) for H,i in ((n+2,n+5),(n+8,3*n-1))]
tests += [(n,eps,n+6,2*n+5,12) for n in (27,39,57) for eps in range(2)]
assert len(tests) == 66 and sum(row[-1] for row in tests) == 612
for row in tests: check(*row)
print('Alternate direct Newton differences + Eq.38 + Eq.42:',len(tests),sum(row[-1] for row in tests))
