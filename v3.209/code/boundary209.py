"""Boundary check using Laurent quotients and a weighted multiplication table.

The quotient algorithm follows border205.py from GST v3.205. All vectors
start at degree zero. A modular dimension is an upper bound in each weight.
Its sum is compared with the characteristic-zero lower bound from the
stable set count. Matching lengths certify every coefficient over Q.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from math import comb, gcd, isqrt
from functools import cache
from flint import fmpz_poly as Poly, nmod_mat

P = 65521
assert all(P%d for d in range(2, isqrt(P)+1))
X = Poly([0, 1])

@cache
def rectangle(h, r):
    if not h or not r:
        return Poly([1])
    return rectangle(h-1,r) + X**h * rectangle(h,r-1)


def simultaneous(degrees):
    """Laurent equations, with commutation of the earlier reductions."""
    m,*other=sorted(degrees)
    # Each exponent uses one byte. At weights <= 159 there is no carry.
    a = {j:1<<(8*(j-2)) for j in range(2,m+1)}
    B = [[0]]
    T = {}
    cf = {(d,0):[1] for d in other}
    for w in range(1,160):
        var=range(2,min(m,w)+1)
        serial=sorted({b+a[j] for j in var for b in B[w-j]},reverse=True)
        ix={b:i for i,b in enumerate(serial)}
        Z={j:[ix[b+a[j]] for b in B[w-j]] for j in var}
        n=len(ix)
        rows=[]
        def put(row,j,vec,sign):
            for e,c in vec:
                row[Z[j][e]]=(row[Z[j][e]]+c*sign)%P
        for i in var:
            for j in range(i+1,min(m,w-i)+1):
                for left,right in zip(T[w-i,j],T[w-j,i],strict=True):
                    if (len(left)==len(right)==1 and left[0][1]==right[0][1]
                        and Z[i][left[0][0]]==Z[j][right[0][0]]):
                        continue
                    row=[0]*n
                    put(row,i,left,1)
                    put(row,j,right,-1)
                    if any(row):
                        rows.append(row)
        # Coefficients of d Z' P_d - m Z P_d', through the last weight.
        keep={}
        for d in other:
            if w>=d+m:
                continue
            row=[0]*n
            for i in var:
                if w-i<=d:
                    put(row,i,enumerate(cf[d,w-i]),m*(w-i)-d*i)
            if w>d:
                if any(row):
                    rows.append(row)
            else:
                keep[d]=row
        if rows:
            R,r=nmod_mat(rows,P).rref()
            piv={}
            l=0
            for i in range(r):
                while not R[i,l]:
                    l+=1
                piv[l]=i
            free=[i for i in range(n) if i not in piv]
        else:
            free=list(range(n))
            piv={}
        B.append([serial[i] for i in free])
        D={k:((t,1),) for t,k in enumerate(free)}
        for k,l in piv.items():
            D[k]=tuple((t,P-v) for t,i in enumerate(free) if (v:=int(R[l,i])))
        for j in var:
            T[w,j]=[D[x] for x in Z[j]]
        for d,row in keep.items():
            v=[0]*len(free)
            for k,x in enumerate(row):
                if x:
                    for j,y in D[k]:
                        v[j]+=x*y
            assert 0<w*m<P
            c=pow(-w*m,-1,P)
            cf[d,w]=[x*c%P for x in v]
        if w>=m and not any(B[-m:]):
            return [len(b) for b in B[:-m]]
    raise ArithmeticError('no terminating zero block')


def squares(p):
    J=[0]+list(range(2,p+1))
    symmetric=sum(X**(i+j) for i in J for j in J if i<=j)
    exterior=sum(X**(i+j) for i in J for j in J if i<j)
    assert symmetric(1)==comb(p+1,2) and exterior(1)==comb(p,2)
    return symmetric, exterior


def check_three():
    # Compare the two coefficients of 1 and X^H after multiplying by 1-X^2.
    lo=(16,18,18,20,20,22,17,19,21)
    hi=(11,13,15,15,17,17,14,14,16)
    s,e=squares(3)
    assert X**16*s+X**15*e==sum(X**i for i in lo)
    assert X**11*s+X**12*e==sum(X**i for i in hi)
    print("p=3 numerator identities OK for both coefficients in X^H")


def check(p,H):
    M=2*p
    q=(p-1)*H-2*M
    assert p>=3 and gcd(M,H)==1 and q>max(M,H)
    assert H>=7 and H%2
    F=(M-1)*(H-1)
    cat,r=divmod(comb(M+H,M),M+H)
    assert not r
    gamma=comb(H+p-2,p-1)
    beta=comb(H+p-2,p)
    correction,r=divmod(p*(p*(H-4)-1),2)
    assert not r
    length=cat-M*beta+H*gamma+correction
    C=simultaneous((M,H,q))
    assert sum(C)==length and len(C)<=F+1
    # Recover Q_1 from the Hilbert series identity in GST v3.208 (5).
    def B(r):
        return ((1+X**M)*rectangle(H,r)+
                sum(X**j for j in range(r+1,M))*rectangle(H-1,r))
    A,rem=divmod((1-X)*rectangle(H,M),1-X**(M+H))
    assert not rem and A(1)==cat
    G=A-Poly(C[::-1])*X**(F+1-len(C))
    E=B(p-1)+X**(2*p)*rectangle(H-2,p)
    Q,rem=divmod(B(p)-X*E-G,X)
    assert not rem
    D=(X**(2*p+2)+X**(2*p+4))*sum(
        X**(4*i)*rectangle(H-2,p-1-i) for i in range(p))
    assert D(1)==2*gamma
    s,e=squares(p)
    extra=(X**(4*p+4)*s*sum(X**i for i in range(0,H-5,2))
          +X**(4*p+3)*e*sum(X**i for i in range(0,H-3,2)))
    assert extra(1)==correction and extra.degree()==H+6*p-3
    assert extra[H+6*p-3]==2 and extra[4*p+4]==1
    assert Q==D+extra and all(t>=0 for t in Q)
    print("p H M q length correction dimQ topQ",p,H,M,q,length,
          correction,Q(1),Q.degree())
    print("C",*C)
    print("Q",*Q)
    print("extra",*extra,flush=True)
    return length

if __name__=="__main__":
    check_three()
    cases=[(3,13),(3,17),(4,9),(4,11),(4,13),(5,9),(8,7),(9,7)]
    lengths=[check(*case) for case in cases]
    print("Boundary triples and total stable length",len(cases),sum(lengths))
