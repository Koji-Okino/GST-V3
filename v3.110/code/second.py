"""Alternative mod-101 check via dense blocks and direct polynomial substitution."""
import limit
import numpy as np
from lifted import (R, a,b,f,h,j,n,o,r,p,i,l,I0,L0,quads,cubics,P,Q,la)
from itertools import combinations

def terms(d,k=6):
    if k==0:
        if d==0: yield ()
        return
    for v in range(d+1):
        for tail in terms(d-v,k-1): yield (v,)+tail

def build():
    slots=[R.gens.index(x) for x in (h,j,r,p,n,o)]
    u,e,v,w,k1,k2=quads
    rows=[k1,k2,2*e+v+w-u,e,r**2*Q-la*L0,2*(h-r)*L0-r*Q*l,
          p**2*P+la*(I0+i+1),2*(j+2-p)*(I0+i+1)-p*P*(i+2),cubics[0]-cubics[3]]
    cols={m:k for k,m in enumerate(m for d in reversed(range(9)) for m in terms(d))}
    A=np.zeros((5292,3003),dtype=np.float64)
    row=0
    for g,d in zip(rows,[2]*3+[3]*5+[4],strict=True):
        for v0,v1 in ((I0,w-u+I0),(L0,u-v+L0),(a,f-h-l-n+o),(b,f-1-i-j+n-o),
                      (i,2+h-j-n+o+p),(l,3-h-j-o-r),(f,1-j-n-o+p)):
            g=g.compose(v0,v1)
        ts=[]
        for m,c in g.items():
            mv=tuple(m[k] for k in slots)
            assert sum(mv)==sum(m)<=d and c==int(c)
            ts.append((mv,int(c)%101))
        for degree in range(9-d):
            for m in terms(degree):
                for k,c in ts:
                    A[row,cols[tuple(x+y for x,y in zip(m,k,strict=True))]]=c
                row+=1
    assert row==len(A)
    return A,cols

def pivots(A):
    A=A.astype(np.int64)
    ids=np.arange(len(A))
    k=0
    cols=[]
    for j in range(A.shape[1]):
        nz=np.flatnonzero(A[k:,j])
        if not len(nz): continue
        t=k+nz[0]
        ids[[k,t]]=ids[[t,k]]
        A[[k,t]]=A[[t,k]]
        A[k]=(A[k]*pow(int(A[k,j]),-1,101))%101
        A[k+1:,j:]=(A[k+1:,j:]-A[k+1:,j,None]*A[k,j:])%101
        k+=1
        cols.append(j)
        if k==len(A): break
    return ids[:k],np.asarray(cols,dtype=int)

def inverse(M):
    n=len(M)
    A=np.hstack((M.astype(np.int64),np.eye(n,dtype=np.int64)))
    for j in range(n):
        t=j+np.flatnonzero(A[j:,j])[0]
        A[[j,t]]=A[[t,j]]
        v=(A[j]*pow(int(A[j,j]),-1,101))%101
        A=(A-A[:,j,None]*v)%101
        A[j]=v
    assert np.array_equal(A[:,:n],np.eye(n))
    return A[:,n:]

def verify():
    A,cols=build()
    # Floats store only exact integers. All dot products use <=96 summands
    # each of magnitude <=10,000, hence every partial sum is exact.
    chosen,rows=[],[]
    start=0
    for j in range(0,A.shape[1],96):
        sel,pc=pivots(A[start:,j:j+96])
        if not len(pc):continue
        pc=pc+j
        chosen.extend(pc)
        selected=A[start+sel]
        T=(inverse(selected[:,pc])@selected)%101
        rows.append((pc,T.astype(np.int64)))
        # Put the selected rows first. All discarded rows are eliminated.
        outside=[start+k for k in sel if k>=len(sel)]
        missing=[start+k for k in range(len(sel)) if k not in sel]
        if missing:A[outside]=A[missing]
        start+=len(pc)
        for k in range(start,len(A),512):
            B=A[k:k+512]
            C=B[:,j:]
            C-=B[:,pc]@T[:,j:]
            np.remainder(C,101,out=C)
    assert start==2951 and not np.any(A[start:])
    chosen=set(chosen)
    free=[m for m,c in cols.items() if c not in chosen]
    assert len(free)==52 and max(map(sum,free))==3
    reductions=np.zeros((3003,52),dtype=np.int64)
    reductions[[cols[m] for m in free]]=np.eye(52,dtype=np.int64)
    for pc,T in reversed(rows):
        reductions[pc]=(-T@reductions)%101
    mats=[]
    for j in range(6):
        target=[tuple(x+(k==j) for k,x in enumerate(m)) for m in free]
        mats.append(reductions[[cols[m] for m in target]])
    Z=np.vstack([M@N-N@M for M,N in combinations(mats,2)])%101
    dims=[]
    for k in range(3):
        basis=Z[pivots(Z)[0]]
        dims.append(len(basis))
        Z=np.vstack([basis]+[basis@M for M in mats])%101
    assert dims==[32,48,52]
    print('Dense rank 2951, free monomials 52, dimensions',*dims)
if __name__=='__main__': verify()
