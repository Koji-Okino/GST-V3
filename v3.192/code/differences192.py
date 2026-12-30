"""Compare finite differences at the original nodes with (45) over Q."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from math import prod,comb
from flint import fmpq as Q, fmpq_poly as Poly, fmpq_mat as Mat
X=Poly([0,1])

def rising(u,j):
    return prod((u+a for a in range(j)),start=Q(1))

def test(p,eps,R,c,mode):
    B=R+p-1
    L=2*B+eps-1
    i=B+p+1
    m=p+1-mode
    h=p+mode
    W={R-1:Q(1)}
    for t in range(R-1,B+p+eps):
        W[t+1]=W[t]*(t+c-m+1)/(t-c)
    A=2*c-m+1
    u=B+c-m+1
    zstar=(A+h-1)/2
    def evaluate(g):
        # Expand g in rising factorials by subtracting the leading term.
        q=g
        a=[Q(0)]*(h+1)
        for j in reversed(range(h+1)):
            a[j]=q[j]
            q=q-a[j]*rising(X+c-m+1,j)
        assert q==0
        def Y(z):
            return sum(a[j]*rising(A+1,j)*(2*B-m+1+j)**eps *
                       rising(u-z,j)*rising(A+1+j-2*z,h-j) for j in range(h+1))
        for k in range(p+1):
            left=sum((-1)**t*comb(2*k,t)*W[B-k+t+d]*g(B-k+t+d)
                     for t in range(2*k+1) for d in range(eps+1))
            coeff=W[B-k]*rising(A-2*k+1,2*k)/rising(B-k-c,2*k)
            coeff/=((B+k-c)**eps * rising(A+1-2*k,h))
            assert left==coeff*Y(k)
        assert Y(zstar)==0
        if mode and R==1:
            assert Y(u)==0
        return [Y(k) for k in range(p+1)]

    top=(i-c*L+(p-1)*c-p*(p-1)//2 if mode else (p-L)*c-p*(p+1)//2)
    basis=[X**j for j in range(p-1)]+[X**p+top*X**(p-1)]
    rows=[evaluate(g*(X-2*B-eps-i if mode else 1)) for g in basis]
    assert Mat(rows).rank()==p
    if not mode or R==1:
        assert Mat([row[:-1] for row in rows]).rank()==p
    if mode and R==1:
        t=X-p
        g=rising(1-p+c-t,p+eps)*(1 if eps else t)
        assert g(2*B+eps+i)
        assert not any(evaluate(g))

total=0
for p in range(1,10):
    for eps in (0,1):
        for c in (Q(3,7),Q(8,3),Q(19,5)):
            for mode in (0,1):
                for R in (1,2,5):
                    if R==1 and not mode:
                        continue
                    test(p,eps,R,c,mode)
                    total+=1
assert total==270
print('270 rational configurations: centered differences, common zeros and ranks agree.')
print('54 boundary kernels at R=1 checked through the additional outer pair.')
