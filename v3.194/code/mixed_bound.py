"""Mixed multiplier ranks after GST v3.193. Python 3.10+, python-flint 0.9.0.

The main calculation truncates by total valuation cost, not by c degree.
The independent N=39 specialization solves (34) by direct evaluation in x.
Run python -B mixed_bound.py with assertions enabled.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from math import gcd, prod
from flint import fmpq, fmpq_mat, fmpq_poly, fmpz_mpoly_ctx
if not __debug__:
    raise RuntimeError("Assertions required")

Z,X,I = fmpz_mpoly_ctx.get(("z","X","i")).gens()


def coefficients(n,p,w):
    """Return (t,r,j) -> [z^t X^r i^j] z^(2n-1) 2^(2n-1) T(1/z) at H=zX.
    Work through z^w, including zeros by omission. Before scaling use (35).
    At step r the stored quantity is z^(r-1) 2^(r-1) (a)_(r+j) v_j.
    """
    H = X*Z
    a = H-n
    b = 2-p
    mod = Z**(w+1)
    v = [a+1,-2*(a+1)]
    for r in range(1,n):
        u = [0]*(r+2)
        lam = 1 + Z*(b+r-1)
        for j,t in enumerate(v):
            u[j] += (t*(2*lam + Z*(2*j+a))) % mod
            u[j+1] += (t*2*(a+r+j+1)*(Z*(r-j)-2*lam)) % mod
        v = u
    # zB and zC in (34). The descending loop forms a Horner sum in zC.
    B = 2+Z*b
    C = 1+Z*(H+I+1)
    acc, tail = 0, 1
    for j in reversed(range(n+1)):
        if j<n:
            tail = (tail*(B+j*Z)*(H+j+1))%mod
        acc = (acc*(C+j*Z)+tail*v[j])%mod
    # Divide by z^2 X^2 - (n-1)^2 from the two omitted factors of D_n.
    # Both X and i consume at least one unit of t for each occurrence.
    rhs = {tuple(key):int(x) for key,x in acc.to_dict().items()}
    assert all(r+j<=t<=w for t,r,j in rhs)
    ans = {}
    for t in range(w+1):
        for h in range(t+1):
            for k in range(t-h+1):
                value = ans.get((t-2,h-2,k),0)-rhs.get((t,h,k),0)
                if value:
                    q,rem = divmod(value,(n-1)**2)
                    assert not rem
                    ans[t,h,k]=q
    return ans


def order(value,ell):
    assert value
    e=0
    while value%ell==0:
        value//=ell
        e+=1
    return e


def bound(n,p):
    """Bound every prime power of H. The admissible H divides the product."""
    assert n>=27 and n%2==1 and p in (n-1,n)
    A=prod(range(1,2*n-2,2))
    primes=[q for q in range(3,2*n-2,2) if all(q%t for t in range(3,q,2))]
    pairs=[(q,order(A,q)) for q in primes if order(A,q)>=2]
    W=max(w for _,w in pairs)
    f=coefficients(n,p,W)
    lead=A*2**(2*n-1)
    assert f[0,0,0]==lead
    assert f[2,0,2]*(2*n-3)==-lead*n*(n-3)//2
    assert f[4,2,2]*(2*n-3)==lead*(n-2)
    assert all(t==r+2 for t,r,j in f if j==2 and t-r<=2)
    g=[0]*(W+1)
    for (t,r,j),v in f.items():
        assert 0<=t-r<=2*n-1
        g[t]=gcd(g[t],v)
    product=1
    for ell,w in pairs:
        possible=max((w-order(g[t],ell))//t for t in range(1,w+1) if g[t])
        exponent=max(0,min(possible,w//2))
        product*=ell**exponent
    return W,len(pairs),len(f),product


def sample39():
    """At H=45, i=83 solve (34) directly for v_j(c) from N+1 values of x.
    This uses exact rational arithmetic with no transitions or truncation.
    """
    n=p=39
    H,i,M=45,83,163
    d=(H-n)//2
    a=2*d
    D=M-i
    assert gcd(H,M)==1 and D==80 and M<=2*i and H*(D-1)-2*M==3229
    assert 2*D-H==3*p-2 and H==2*4+n-2
    assert [(x,250-2*i-x) for x in range(1,D+1) if x<=250-2*i-x<=D]==[(x,84-x) for x in range(4,43)]
    c=fmpq_poly([0,1])
    def rise(y,k):
        return prod(y+j for j in range(k))
    mat=fmpq_mat([[rise(x-d-j+1,j)*rise(2*x,n-j) for j in range(n+1)]
                  for x in range(d,d+n+1)])
    samples=[(2*x+1)*rise(x+c+2-p,n-1) for x in range(d,d+n+1)]
    values=fmpq_mat([[f[k] for k in range(n)] for f in samples])
    coeff=mat.solve(values)
    v=[fmpq_poly([coeff[j,k] for k in range(n)]) for j in range(n+1)]
    B,C=2*c+2-p,c+H+i+1
    factor=fmpq(rise(a,2*n+1),2**n*(a+1)*(a+2*n-1))
    T=factor*sum(v[j]*rise(C,j)*rise(B+j,n-j)/(H+j) for j in range(n+1))
    A=prod(range(1,2*n-2,2))
    assert T.degree()==77 and T[77]==A and order(A,5)==10
    assert T[75]/A==fmpq(612577121,25)
    assert all(t.denominator==1 for t in T)
    terms=[int(T[k])*M**k*H**(77-k) for k in range(78)]
    assert [k for k,x in enumerate(terms) if x and order(x,5)<=10]==[75,77]
    assert order(terms[75],5)==10 and order(terms[77],5)==10
    assert (terms[75]+terms[77])%5**11==0
    assert sum(terms)!=0
    print("N=p=39 H=45 i=83 M=163 q=3229 [c^75]T/A=612577121/25")
    print("Two terms of order 10 cancel modulo 5^11. T(M/H) is nonzero.")


def main():
    sample39()
    print("N W pairs terms_p=N terms_p=N-1 bound_p=N bound_p=N-1")
    total=tests=0
    for n in range(27,56,2):
        w,t,k,b=bound(n,n)
        w1,t1,k1,b1=bound(n,n-1)
        assert (w,t)==(w1,t1)
        assert b==b1=={39:5,43:3}.get(n,1)
        assert max(b,b1)<n+2
        print(n,w,t,k,k1,b,b1,flush=True)
        total+=k+k1
        tests+=t
    print("30 truncated polynomials,",total,"nonzero terms,",tests,"(N,prime) pairs for both p.")
    print("No new exception at odd N from 27 through 55.")


if __name__=="__main__":
    main()
