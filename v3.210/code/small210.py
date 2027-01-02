"""Exact checks below M=2p by a simultaneous Laurent quotient.

Enumerate the stable sets by their residue minima. The quotient algorithm
is adapted from GST v3.209, boundary209.py. It uses the same differential
equations and performs a triangular subset of the commutations first.
All NumPy calculations are over signed 64-bit integers. Dot products have
at most 4096 terms, taken modulo P before the next multiplication. Other
sums use fewer than 160 terms. The bound 2*4096*P**2 is below 2**63.
The dimension in each weight modulo P bounds the rational dimension
from above. Equality of the sum with the stable-set count certifies all
coefficients in characteristic zero.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
from math import comb, gcd, isqrt
from functools import cache
from flint import fmpz_poly as Poly, nmod_mat
import numpy as np

P=65521
assert all(P%d for d in range(2,isqrt(P)+1))
X=Poly([0,1])

@cache
def rectangle(h,r):
    if h*r==0:return X**0
    return rectangle(h-1,r)+X**h*rectangle(h,r-1)

def simultaneous(degrees, P=P, reverse=False):
    """Compute the simultaneous quotient one weight at a time."""
    m,*other=sorted(degrees)
    unit={i:1<<(8*(m-i if reverse else i-2)) for i in range(2,m+1)}
    B=[{0:0}]
    T={}
    known={(d,0):np.array([1],dtype=np.int64) for d in other}
    for w in range(1,160):
        var=range(2,min(w,m)+1)
        # One serial per monomial obtained by taking one step from
        # an earlier basis. The chosen last variable is arbitrary.
        last={b+unit[i]:i for i in var for b in B[w-i]}
        serial=sorted(last)
        ind={b:k for k,b in enumerate(serial)}
        Z={i:np.array([ind[b+unit[i]] for b in B[w-i]],dtype=int) for i in var}
        # Reject any monomial having an immediately smaller divisor
        # outside its earlier basis. This is one commutation relation.
        candidates=[]
        eliminate={}
        for k,b in enumerate(serial):
            for j in var:
                if (b//unit[j])%256 and b-unit[j] not in B[w-j]:
                    i=last[b]
                    r=B[w-i-j][b-unit[i]-unit[j]]
                    v=T[w-j,i][r]
                    nz=np.flatnonzero(v)
                    assert (Z[j][nz]<k).all()
                    eliminate[k]=(v[nz],Z[j][nz])
                    break
            else:
                candidates.append(k)
        n=len(candidates)
        assert len(serial)<4096
        R=np.zeros((len(serial),n),dtype=np.int64)
        R[candidates,np.arange(n)]=1
        for k,(v,js) in eliminate.items():
            R[k]=v@R[js]%P
        mult={i:R[Z[i]] for i in var}
        rows=[]
        for i in var:
            for j in range(i+1,min(m,w-i)+1):
                # Both orders on every preceding basis.
                diff=(T[w-i,j]@mult[i]-T[w-j,i]@mult[j])%P
                nonzero=np.any(diff,axis=1)
                if nonzero.any():rows.append(diff[nonzero])
        keep={}
        for d in other:
            if w>=d+m:continue
            v=np.zeros(n,dtype=np.int64)
            for i in var:
                if w-i<=d:
                    v+=((m*(w-i)-d*i)%P)*(known[d,w-i]@mult[i]%P)
            if w>d:
                if v.any():rows.append((v%P)[None,:])
            else:
                assert 0<w*m<P
                keep[d]=(v%P)*pow(-w*m,-1,P)%P
        if rows:
            # Higher column codes are eliminated before lower ones.
            A=np.vstack(rows)
            rr,rank=nmod_mat(A[:,::-1].tolist(),P).rref()
            if rank:
                pivots=np.array(rr.tolist()[:rank],dtype=np.int64)[:,::-1]
                piv=n-1-np.argmax(pivots[:,::-1]!=0,axis=1)
                free=np.setdiff1d(np.arange(n),piv)
                red=np.zeros((n,len(free)),dtype=np.int64)
                red[free]=np.eye(len(free),dtype=np.int64)
                red[piv]=-pivots[:,free]%P
                R=R@red%P
                keep={d:v@red%P for d,v in keep.items()}
            else:free=range(n)
        else:
            free=range(n)
        B.append({serial[candidates[k]]:j for j,k in enumerate(free)})
        for i in var:T[w,i]=R[Z[i]]
        for d in keep:known[d,w]=keep[d]
        if w>=m and not any(B[-m:]):
            return [len(layer) for layer in B[:-m]]
    raise ArithmeticError("no terminating zero block")


def stable(M,H,q):
    """Enumerate Apéry minima of sets stable under M,H,q, containing 0."""
    a,b=sorted((M,H))
    mins=[0]*a
    t=q*pow(b,-1,a)%a
    def rec(i):
        if i==a:return 1
        # The min in residue i*b mod a is bounded by the previous min + b.
        lo=0
        hi=mins[i-1]+b
        f=(i+t)%a
        g=(i-t)%a
        # Each constraint m_{j+t} <= m_j + q enters as soon as both
        # endpoints have been assigned.
        if f<i:lo=max(0,mins[f]-q)
        if g<i:hi=min(hi,mins[g]+q)
        count=0
        for x in range(lo+(i*b-lo)%a,hi+1,a):
            mins[i]=x
            count+=rec(i+1)
        return count
    return rec(1)


def check(p,H,M):
    q=(M-p-1)*H-2*M
    assert p>=2 and M<2*p and gcd(M,H)==1 and q>max(M,H)
    F=(M-1)*(H-1)
    L=stable(M,H,q)
    C=simultaneous((M,H,q))
    assert len(C)<=F+1 and sum(C)==L
    # Identities for the two-tail quotient, GST v3.209 (2), (4)-(6).
    def B(r):
        return ((1+X**M)*rectangle(H,r)+
                sum(X**j for j in range(r+1,M))*rectangle(H-1,r))
    A,rem=divmod((1-X)*rectangle(H,M),1-X**(M+H))
    assert not rem and A(1)*(M+H)==comb(M+H,M)
    G=A-Poly(C[::-1])*X**(F+1-len(C))
    E=B(p-1)+X**(2*p)*rectangle(H-2,p)
    Q,rem=divmod(B(p)-X*E-G,X)
    assert not rem and all(t>=0 for t in Q)
    D=(X**(2*p+2)+X**(2*p+4))*sum(
        X**(4*i)*rectangle(H-2,p-1-i) for i in range(p))
    assert D(1)==2*comb(H+p-2,p-1)
    # Separate calculation of dim S_k - B^circ_k using (11) and (30).
    cut=4*p+3
    ring=X**0
    for j in range(2,H+1):
        ring=(ring*sum(X**u for u in range(0,cut+1,j))).truncate(cut+1)
    def R(r):return rectangle(H,r)-X*rectangle(H,r-1)
    Bcirc=X**(M+1)*(R(p)-X**(H-1)*R(p-1))*sum(X**j for j in range(cut+1))
    diff=Q-D
    assert (X*diff-(ring-A-Bcirc)).truncate(cut+1)==0
    # Tests below refer only to the listed triples.
    negative=[i for i,t in enumerate(diff) if t<0]
    positive=[i for i,t in enumerate(diff) if t>0]
    assert negative[0]==2*M+2 and diff[negative[0]]==-1
    assert negative[-1]<positive[0]
    if (p,H,M)==(8,9,14):
        assert positive[0]==38 and diff[38]==1
    else:
        assert positive[0]==4*p+2*(2*p-M)+3
    assert positive==list(range(positive[0],diff.degree()+1))
    print("p H M q L dimQ topQ sumDiff firstNeg lastNeg firstPos coeffPos",
          p,H,M,q,L,Q(1),Q.degree(),diff(1),negative[0],negative[-1],
          positive[0],diff[positive[0]])
    print("C",*C)
    print("Q",*Q)
    print("Q-D",*diff,flush=True)
    return L

if __name__=="__main__":
    cases=[(4,15,7),(4,16,7),(5,10,9),(5,11,9),
           (6,9,11),(6,11,10),(7,8,13),(8,9,14),(8,10,13)]
    lengths=[check(*case) for case in cases]
    print("Triples, stable sets, coefficients through 4p+3",
          len(cases),sum(lengths),sum(4*p+4 for p,H,M in cases))
