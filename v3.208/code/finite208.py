"""Two coefficient tails using the free module of GST v3.189, (33).
All linear algebra is over the prime field indicated below.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).with_name("limit.py")))
from math import comb, gcd
from functools import cache
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
import numpy as np
from flint import fmpz_poly as Poly
P=65521
X=Poly([0,1])
assert all(P%i for i in range(2,257))

def inv(j):
    return pow(j,-1,P)

@cache
def rect(h,r):
    if h==0 or r==0: return Poly([1])
    return rect(h,r-1)+X**r*rect(h-1,r)

def predicted(M,H):
    def B(r):
        return (1+X**M)*rect(H,r)+sum(X**j for j in range(r+1,M))*rect(H-1,r)
    E=B(2)+X**6*rect(H-2,3)
    D=(X**8+X**10)*(rect(H-2,2)+X**4*rect(H-2,1)+X**8)
    assert D(1)==H*(H+1)
    return B(3),B(3)-X*(E+D)

def zeros(*shape):
    return np.zeros(shape,dtype=np.int64)

def echelon(mat):
    # Return independent rows and their pivot positions, with identity there.
    piv=[]
    assert mat.shape[1] <= 512
    # Entries begin in [0,P). Reduce only the pivot column and pivot
    # row. At most 512 subtractions of products below P^2 accumulate.
    for j in range(mat.shape[1]):
        mat[:,j]%=P
        r=len(piv)
        choices=np.flatnonzero(mat[r:,j])
        if not len(choices):
            continue
        i=r+choices[0]
        if i!=r:
            mat[[r,i]]=mat[[i,r]]
        mat[r,j:]=((mat[r,j:]%P)*inv(int(mat[r,j])))%P
        targets=np.flatnonzero(mat[:,j])
        targets=targets[targets!=r]
        mat[targets,j:]-=mat[targets,j,None]*mat[r,j:]
        piv.append(j)
    return mat[:len(piv)]%P,piv

def mm(u,v):
    # Exact integer dot products of residues.
    assert v.shape[0]<=512
    return u @ np.asfortranarray(v) % P

def check(M,H):
    assert H in (7,8) and 7<=M<=35
    assert M>6 and gcd(M,H)==1 and (M-4)*H-2*M>max(M,H)
    B,G=predicted(M,H)
    a,c=H*inv(M)%P,M*inv(H)%P
    # Polynomial basis t_0=1 and t_i' = v^(i-4) Delta for i>=4.
    # b_i=sc[i]*t_i and Delta=sum delta[h]*b_h*v^(3-h).
    sc=[1,1,1,1,(-c)%P]
    for i in range(5,M+1):
        sc.append(sc[i-1]*(i-4-c)*inv(i-4)%P)
    assert all(sc)
    delta=[1]*4
    for i in range(2,-1,-1):
        delta[i]=delta[i+1]*(c+3-i)*inv(3-i)%P
    @cache
    def product(i,j):
        # t_i t_j, terms b_l t_{i+j-l} by differentiation and integration.
        assert i>=4 and j>=4
        return [(l,i+j-l,delta[l]*(inv(i-l)+inv(j-l))%P)
                for l in range(4) if i+j-l<=M]

    # Matrices act on row vectors from the right.
    # mb[k,j] maps from weight k-j to k by b_j. Each chosen basis
    # vector is t_k itself or b_l times an earlier vector.
    mb={}
    basis=[[(0,0)]]
    zero=np.ones((1,1),dtype=np.int64)
    L={(0,0):zero[0]}
    image=[zero]
    ranks=[1]
    cap=min(M,H)
    for k in range(1,M+3*H+1):
        low=range(1,min(3,k)+1)
        words=[(l,s) for l in low for s in range(len(basis[k-l]))]
        if 4<=k<=M: words.append((0,k))
        N=len(words)
        assert N<=512
        pos={t:i for i,t in enumerate(words)}
        # Tentative columns b_l times bases and t_k, before new relations.
        def slot(l):
            i=pos[l,0]
            return slice(i,i+len(basis[k-l]))
        rows=[]
        for l in low:
            for j in range(l+1,min(3,k-l)+1):
                row=zeros(len(basis[k-l-j]),N)
                row[:,slot(l)]=mb[k-l,j]
                row[:,slot(j)]=(-mb[k-j,l])%P
                rows.append(row)
        # Construct T=t_i R_n in descending i, with i+n=k.
        # n R_n=sum_h ((1+a)h-n)b_h R_{n-h}.
        raw={}
        for i in list(range(min(M,k),3,-1))+[0]:
            n=k-i
            if n==0:
                val=zeros(N)
                val[-1]=1
            else:
                val=zeros(N)
                for h in range(max(1,n-H),min(n,M)+1):
                    factor=(((1+a)*h-n)*sc[h])%P
                    if h<=3:
                        val[slot(h)]+=L[i,n-h]*factor
                    elif i==0:
                        val+=raw[h]*factor
                    else:
                        for l,t,z in product(i,h):
                            if l: val[slot(l)]+=L[t,n-h]*(factor*z%P)
                            else: val+=raw[t]*(factor*z%P)
                val=(val%P)*inv(n)%P
            if n>H:
                rows.append(val[None,:])
            else:
                raw[i]=val

        # All rows are relations. Equality to the characteristic-zero
        # dimension verifies the quotient basis after reduction.
        if rows:
            rr,pivots=echelon(np.concatenate(rows))
        else:
            pivots=[]
        free=[i for i in range(N) if i not in pivots]
        assert len(free)==B[k],(M,H,k,len(free),B[k])
        basis.append([words[i] for i in free])
        R=zeros(N,len(free))
        R[free,:]=np.eye(len(free),dtype=np.int64)
        if pivots: R[pivots,:]=(-rr[:,free])%P
        for i,val in raw.items():
            L[i,k-i]=mm(val,R)
        for l in low:
            mb[k,l]=R[slot(l)]
        for j in range(4,min(cap,k)+1):
            # Multiply b_j by each chosen basis word of weight k-j.
            # If it starts b_l move b_l outside. Otherwise use t_i t_j.
            terms=zeros(len(basis[k-j]),N)
            for ix,(l,s) in enumerate(basis[k-j]):
                if l:
                    terms[ix,slot(l)]=mb[k-l,j][s]
                elif not s:
                    terms[ix]=raw[j]*sc[j]%P
                else:
                    for h,t,z in product(s,j):
                        if h: terms[ix,slot(h)]+=L[t,0]*(sc[j]*z%P)
                        else: terms[ix,-1]+=sc[j]*z%P
            mb[k,j]=mm(terms%P,R)

        # Horner evaluation of centered b_j, for 2 <= j <= min(H,M).
        rows=[]
        for j in range(2,min(k,cap)+1):
            src=image[k-j]
            if src is not None:
                y=src*(comb(M,j)%P)%P
                for l in range(1,j+1):
                    y=(mm(y,mb[k-j+l,1])*(-inv(M))+mm(src,mb[k-j+l,l])*(comb(M-l,j-l)%P))%P
                rows.append(y)
        if rows:
            rr,piv=echelon(np.concatenate(rows))
            r=len(piv)
        else:
            r=0
        image.append(rr.copy() if r else None)
        ranks.append(r)
        assert r==G[k],(M,H,k,r,G[k])
    assert Poly(ranks)==G
    print(M,H,(M-4)*H-2*M,B(1),len(ranks),*ranks,flush=True)
    product.cache_clear()

if __name__=='__main__':
    print('M H q dimB count ranks_from_zero')
    for H in (7,8):
        for M in range(7,32):
            if gcd(M,H)==1 and (M-4)*H-2*M>max(M,H):
                check(M,H)
