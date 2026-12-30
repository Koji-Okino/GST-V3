'''Alternate calculation of the determinants in Section 4, using (39)-(40), (43) and (47).'''
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))

from flint import fmpz_mpoly_ctx
from math import gcd,prod,isqrt
ctx=fmpz_mpoly_ctx.get(('c','i','R'))
c,i,R=ctx.gens()
def det(columns):
    # Fraction-free Bareiss
    A=[a[:] for a in columns]
    d=1
    for t in range(len(A)-1):
        for x in range(t+1,len(A)):
            for y in range(t+1,len(A)):
                u=A[t][t]*A[x][y]-A[t][y]*A[x][t]
                z,r=divmod(u,d); assert not r
                A[x][y]=z
        d=A[t][t]
        assert d
    return A[-1][-1]
def symbolic(p,ep):
    d=2*p-2+ep
    L=2*R+d-1
    # Scale the first weight, then use (41) and (47).
    # Use -G from (43) with columns indexed by increasing x.
    W=prod(R+t-c for t in range(d))
    terms=[]
    for t in range(d+1):
        x=R+t
        T=[x**j for j in range(p-1)]
        T.append(x**(p-1)*(x+i-c*L+(p-1)*c-p*(p-1)//2))
        terms.append([W*(2*R+d+i-x)*y for y in T])
        if t<d:
            W,r=divmod(W*(x+c-p+1),x-c); assert not r
    f=det([[u+v for u,v in zip(terms[t],terms[d-t])] for t in range(p)])
    assert f
    if (p,ep)==(1,0):
        assert f==2*(R+i)*(R+i-c*(2*R-1))
        return None
    # Factor removals by polynomial division, no calls to factorization
    f=f//f.content()
    linear=[R+i+p-1]
    for t in range(p):linear.extend([R+t,c-t,2*c-1-2*t])
    for t in range(1,p):linear.append(R+c-t)
    for t in range(2*p):linear.extend([2*R+t,R-c+t])
    for g in linear:
        while True:
            q,r=divmod(f,g)
            if r:break
            f=q
    degree=f.degrees()[0]
    A=[int(a) for u,a in f.to_dict().items() if u[0]==degree]
    assert len(A)==1 and (degree,0,0) in f.to_dict()
    return abs(A[0])
def trial(p,ep,A):
    # Enumerate domains for M and i, verify determinant rank via Gaussian elimination modulo 1e9+7, using raw (39)–(40).
    P=1000000007
    assert all(P % t for t in range(2, isqrt(P)+1))
    inv=lambda u:pow(u,-1,P)
    totals=[0,0]
    for H in range(3,A+1):
        if A%H:continue
        if (H+3*p-2+ep)%2:continue
        v=(H+3*p-2+ep)//2
        if v-2*p+2-ep<2:continue
        for M in range(v+1,max(H*(v-1)//2,H+v+p)+1):
            if gcd(H,M)!=1:continue
            for I in {M-v,v-1}:
                D=M-I
                if (D if M<=2*I else I+1)!=v:continue
                if H*(D-1)<=2*M:continue
                n=H+2*I+p
                if M>2*I and n<=M+I+1:continue
                L=n-2*I-1
                pairs=[(x,L+1-x) for x in range(1+(M>2*I),v+1) if x<=L+1-x<=v]
                assert len(pairs)==p
                C=M*inv(H)%P
                X={I+1:1}
                for h in range(I, min(x for x,y in pairs)-1,-1):
                    X[h]=X[h+1]*(h-C)*inv(h+C)%P
                def raw(t,x):
                    if t==0: z=inv(C*L)-inv(I+x)
                    elif t==1:z=inv(C+x-1)-inv(I+x)
                    else:z=inv(prod(C+x-u for u in range(1,t+1)))
                    return z*X[x]%P
                B=[[ (raw(t,x)+raw(t,y))%P for x,y in pairs] for t in range(p)]
                for j in range(p):
                    b=next(k for k in range(j,p) if B[k][j])
                    B[j],B[b]=B[b],B[j]
                    for k in range(j+1,p):
                        alpha=B[k][j]*inv(B[j][j])%P
                        B[k]=[(a-alpha*b)%P for a,b in zip(B[k],B[j])]
                totals[int(M>2*I)]+=1
    return totals
if __name__=="__main__":
    coefficients=[None,1,1,3,3,15,15,105,105,945]
    for p in range(1,6):
        for ep in range(2):
            A=symbolic(p,ep)
            assert A==coefficients[2*(p-1)+ep]
            if A is None:
                print("p=1 even determinant verified by expansion")
                continue
            counts=trial(p,ep,A)
            assert counts=={(4,1):[1665,42],(5,0):[1707,41]}.get((p,ep),[0,0])
            print("p",p,"parity",ep,"leading coefficient",A,"ranks modulo 1000000007",*counts)

