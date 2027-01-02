"""Rational ranks of the coefficient arrays and their intersections."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).with_name("limit.py")))
from functools import cache
from math import gcd, factorial
from flint import fmpz_mat, fmpz_poly
X=fmpz_poly([0,1])

@cache
def rect(h,r):
    if r<0: return 0*X
    if not h*r: return X**0
    return rect(h-1,r)+X**h*rect(h,r-1)

@cache
def cols(h,k):
    if h==1: return [()] if k==0 else []
    return [u+(t,) for t in range(k//h+1) for u in cols(h-1,k-t*h)]

def rank(rows):
    return fmpz_mat(rows).rank() if rows else 0

def check(p,H,M,kmax):
    assert gcd(M,H)==1 and (M-p-1)*H-2*M>max(M,H)
    assert 2*p<=M
    R=lambda j:rect(H,j)-X*rect(H,j-1)
    gap=X**(M+1)*(R(p)-X**(H-1)*R(p-1))
    A,rem=divmod((1-X)*rect(H,M),1-X**(M+H))
    assert not rem
    correction=0*X
    if M==2*p:
        J=[0]+list(range(2,p+1))
        for i in J:
            for j in J:
                if i<=j: correction+=sum(X**(i+j+4*p+4+t) for t in range(0,H-5,2))
                if i<j: correction+=sum(X**(i+j+4*p+3+t) for t in range(0,H-3,2))
    fact=[factorial(i) for i in range(kmax+1)]
    cf=[1]
    for t in range(kmax): cf.append(cf[-1]*(M-t*H))
    loss=delta=0
    for k in range(kmax+1):
        D=cols(H,k)
        if not D:
            assert k==1
            continue
        Y,S,Z,union=[],[],[],[]
        for w in range(k+1):
            for m in cols(H,w):
                if sum(m)>p and w>=k-M: continue
                # Scale each column by H^|d| d! and each row by H^(-|m|).
                row=[]
                for d in D:
                    if any(i>j for i,j in zip(m,d)):
                        row.append(0)
                        continue
                    t=cf[sum(d)-sum(m)]
                    for i,j in zip(m,d): t*=fact[j]//fact[j-i]
                    row.append(t)
                union.append(row)
                if sum(m)<=p: Y.append(row)
                if w<k-M: S.append(row)
                if sum(m)<=p and w<k-M: Z.append(row)
        y,s,z,u=map(rank,(Y,S,Z,union))
        cap=sum(d[1]//2+sum(d[2:])<=p for d in D)
        assert y==cap and len(D)-s==A[k]
        inter=y+s-u
        b=sum(gap[i] for i in range(k+1))
        if H>=5 and k<=M+2*p+4: assert inter==z==b
        assert inter>=z and b>=z
        assert inter-b==(correction[k-1] if k else 0),(p,H,M,k,inter,b)
        if k<=M+2*p+2: assert z==s==b
        print(p,H,M,k,len(D),y,s,z,inter,b,inter-b,inter-z)
        loss+=inter-b
        delta+=inter-z
    print("Totals",p,H,M,kmax,loss,delta,flush=True)

def differences():
    """Compute signed sums directly, then compare the closed expressions."""
    from fractions import Fraction
    from math import prod, comb
    def fall(y,k):
        return prod(y-i for i in range(k))
    def probe(fives,s,r):
        assert fives+2*s+3*r==u
        A=B=0
        for i in range(N-fives+1):
            for j in range(fives+1):
                d2,d3=s+2*i+j,r+j
                w=((-1)**(i+j)*comb(N-fives,i)*comb(fives,j))/(c-s-r-i-j)
                A+=w*fall(d2,N)
                B+=w*d3*fall(d2,N-1)
        scale=fall(c-s-r,N+1)/((-1)**N*factorial(N))
        return (A*scale,B*scale)
    counts=[0]*6
    for p in range(2,13):
        N=p+1
        for H in range(5,17):
            for M in range(2*p,2*p+13):
                if gcd(M,H)!=1 or (M-p-1)*H-2*M<=max(M,H):
                    continue
                c=Fraction(M,H)
                for k in (M+2*p+3,M+2*p+4):
                    u=k-4*N
                    if u<0:
                        counts[0]+=1
                        continue
                    if u==1:
                        A,B=probe(1,0,0)
                        assert A==c*fall(2*c-1,N-1)!=0
                        counts[1]+=1
                    else:
                        r=u%2
                        s=(u-3*r)//2
                        A,B=probe(0,s,r)
                        assert A==fall(2*c-s-2*r,N)!=0
                        counts[2]+=1
                    if k==M+2*p+3 or u<2:
                        continue
                    if u%2:
                        s=(u-3)//2
                        L=probe(0,s,1)
                        R=probe(1,s+1,0)
                        y=c-s-1
                        D=s+2*y
                        h=fall(D,N-1)
                        assert L==((D-N+1)*h,h) and R==(c*h,y*h/N)
                        assert L[0]*R[1]-L[1]*R[0]==(y+c)*(y-N)*h*h/N
                        counts[3]+=1
                    else:
                        s=(u-2)//2
                        L=probe(0,s+1,0)
                        R=probe(2,s,0)
                        y=c-s
                        D=s+2*y
                        assert L[0]!=0 and L[1]==0
                        assert R[1]==2*y*c*fall(D-2,N-2)/N
                        counts[4]+=1
                    assert L[0]*R[1]!=L[1]*R[0]
                if M==2*p:
                    u=1
                    assert probe(1,0,0)[0]!=0
                    counts[5]+=1
    print("Differences",*counts)


if __name__=="__main__":
    print("p H M k columns Y S Z intersection cutoff finite_delta one_tail_delta")
    for case in [(2,4,13,18),(3,5,11,23),(4,5,13,27),(3,7,8,24),
                 (4,6,11,26),(4,9,8,24),(3,13,6,20),(5,7,11,22)]:
        check(*case)
    differences()
