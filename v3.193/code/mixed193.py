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


def reflected(n,p,h,i,c):
    """Directly solve the rank question in the old reflected coordinates."""
    parity=n-p
    r=(h-n)//2+1
    d=2*p-2+parity
    L=2*r+d-1
    weight=[fmpq(1)]
    for j in range(d):
        weight.append(weight[-1]*(r+j+c-p+1)/(r+j-c))
    def term(k,j):
        x=r+j
        g=x**k if k<p-1 else x**(p-1)*(x+i-c*L+(p-1)*c-p*(p-1)//2)
        return weight[j]*(r+d-j+i)*g
    mat=fmpq_mat([[term(k,j)+term(k,d-j) for j in range(p)] for k in range(p)])
    return mat.det()


def compare(n,p,f):
    # At h fixed, the determinant is a nonzero constant in i times the
    # polynomial times a common factor independent of i, and additionally
    # times i+R+p-1 if parity=0. Compare by exact ratios.
    samples=0
    for h in (n+2,n+6):
        c=fmpq(3*h+1,h)
        ratio=None
        for i in (2*n+2,2*n+7,3*n+8):
            t=reflected(n,p,h,i,c)
            coeffs=f.subs({"H":h,"I":i}).to_dict()
            val=sum(int(v)*c**k for (_,_,k),v in coeffs.items())
            if p==n:
                val*=i+(h-n)//2+p
            assert val and t
            if ratio is None:
                ratio=t/val
            assert t==ratio*val
            samples+=1
    return samples


def verify():
    checks=samples=terms=0
    for n in range(2,26):
        if n%2==0 and n>8:
            continue
        A=prod(range(1,2*n-2,2))
        lead=A*2**(2*n-1)
        g=[0]*(2*n)
        for p in (n-1,n):
            f=scalar(n,p)
            assert f.degrees()[2]==2*n-1
            second=-(H**2+2*H*I+H*p-n*n+3*n*p-2*n-2*p+2)
            top=lead*X**(2*n-1)+(lead//2)*second*X**(2*n-2)
            assert (f-top).degrees()[2]<=2*n-3
            checks+=1
            if n<=9:
                samples+=compare(n,p,f)
            data=f.to_dict()
            terms+=len(data)
            for (r,i,k),v in data.items():
                j=2*n-1-k+r
                if j<len(g):
                    g[j]=gcd(g[j],int(v))
        assert g[0]==lead
        if n%2==0:
            continue
        test=0
        for ell,w in factors(A):
            if w<2:
                continue
            assert w<len(g)
            for j in range(1,w+1):
                assert g[j]%(ell**(w+1-j))==0,(n,ell,w,j)
            test+=1
        print("N",n,"odd prime divisors of multiplicity at least two checked",test)
    print("Polynomials checked",checks,"nonzero terms",terms)
    print("Rational comparisons with the reflected determinant",samples)
    print("No new exception for N <= 25.")


if __name__=="__main__":
    verify()
