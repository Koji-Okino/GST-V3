"""Two ranks in each rectangle, for the finite remainder of a uniform bound.

The test uses the original generators of the rectangle, not dual columns.
Vectors act on the left. All array entries are exact signed int64 integers.
A dot product uses at most 15*4096 residues on either side. Adjacent
operations on residues use at most 16 terms and factors at most P,
including binomial coefficients with upper index <=16. The bounds
15*4096*P**2 and 16*P**2 are both below 2**63.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).with_name("limit.py")))
from itertools import combinations_with_replacement
from math import comb, gcd
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
import numpy as np
from flint import nmod_mat

P=65521
assert all(P%i for i in range(2,257))
PAIRS=[(p,h) for p,lo,hi in [(3,9,14),(4,7,10),(5,6,8),(6,5,6),(7,5,6),
                                (8,5,5),(9,5,5),(10,5,5)] for h in range(lo,hi+1)]


def zeros(*shape):
    return np.zeros(shape,dtype=np.int64)

def blocks(n,p,a,swap=False):
    """Return grade slices and multiplication by F_1,...,F_n."""
    N=n*p
    dims=[1]+[0]*N
    for j in range(1,p+1):
        for w in range(j,N+1):
            dims[w]+=dims[w-j]
        for w in range(N,n+j-1,-1):
            dims[w]-=dims[w-n-j]
    assert sum(dims)==comb(n+p,p)
    offsets=[0]
    for d in dims: offsets.append(offsets[-1]+d)
    slices=[slice(s,t) for s,t in zip(offsets,offsets[1:])]
    E={}
    F=[np.array([1],dtype=np.int64)]
    # At weight w take all e_i times the preceding basis of weight w-i.
    # Write commutativity relations in these coordinates. Multiples of
    # earlier tails already vanish in the preceding bases.
    for w in range(1,N+1):
        parts={}
        size=0
        for i in range(1,min(p,w)+1):
            parts[i]=slice(size,size+dims[w-i])
            size+=dims[w-i]
        terms=zeros(size)
        rows=[]
        for i in parts:
            for j in range(1,min(i-1,w-i)+1):
                B=zeros(dims[w-i-j],size)
                B[:,parts[i]]=E[w-i,j]
                B[:,parts[j]]=-E[w-j,i]
                rows.append(B)
            if w-i<=n:
                # w F_w = sum_i ((1+a)i-w) e_i F_{w-i}.
                t=(((1+a)*i-w)*pow(w,-1,P))%P
                terms[parts[i]]=F[w-i]*t%P
        if n<w<=n+p: rows.append(terms[None,:])
        if rows:
            matrix=nmod_mat((np.vstack(rows)%P).tolist(),P)
            rr,r=matrix.rref()
            assert size-r==dims[w]
            if r:
                A=np.array(rr.tolist()[:r],dtype=np.int64)
                pivots=np.argmax(A!=0,axis=1)
                free=np.setdiff1d(np.arange(size),pivots)
                assert len(free)==dims[w]
                reduce=zeros(size,dims[w])
                reduce[free,:]=np.eye(dims[w],dtype=np.int64)
                reduce[pivots,:]=(-A[:,free])%P
            else:
                reduce=np.eye(size,dtype=np.int64)
        else:
            assert size==dims[w]
            reduce=np.eye(size,dtype=np.int64)
        for i in parts: E[w,i]=reduce[parts[i],:]
        if w<=n: F.append(terms@reduce%P)

    if swap:
        # Degree p variables now represent the original F_1,...,F_n.
        E.update({(w,0):np.eye(dims[w],dtype=np.int64) for w in range(N+1)})
        return slices,E
    # The same recurrence gives the maps for F_j from every basis layer.
    G={(w,0):np.eye(dims[w],dtype=np.int64) for w in range(N+1)}
    for j in range(1,n+1):
        for w in range(j,N+1):
            T=zeros(dims[w-j],dims[w])
            for i in range(1,min(j,p)+1):
                factor=(((1+a)*i-j)*pow(j,-1,P))%P
                T+=((G[w-i,j-i]@E[w,i])%P)*factor
            G[w,j]=T%P
        assert np.array_equal(G[j,j][0],F[j])
    return slices,G

def centered(H,S,G):
    """Build multiplication by C_j in bands of width j after v=1."""
    n=H-1
    N=len(S)-1
    q=pow(H,-1,P)
    C={}
    for j in range(2,H+1):
        mats=[]
        for w in range(N+1):
            mats.append(G[w,0]*comb(H,j))
        # Horner step i multiplies by (1-F_1)/H, then adds
        # binom(H-i,j-i)*(F_i-F_{i-1}). Descending order preserves
        # both previous operators ending in grades w and w-1.
        for i in range(1,j+1):
            t=comb(H-i,j-i)
            for w in range(N,-1,-1):
                s=max(0,w-i)
                A=zeros(S[w].stop-S[s].start,S[w].stop-S[w].start)
                B=mats[w]
                A[-B.shape[0]:,:]+=B
                if w:
                    B=mats[w-1]
                    A[:B.shape[0],:]-=B@G[w,1]
                A=(A%P)*q
                if i<=min(n,w): A[:G[w,i].shape[0],:]+=t*G[w,i]
                if i-1<=w:
                    r=S[w-i+1].start-S[s].start
                    A[r:r+G[w,i-1].shape[0],:]-=t*G[w,i-1]
                mats[w]=A%P
        C[j]=[(slice(S[max(0,w-j)].start,S[w].stop),S[w],m)
              for w,m in enumerate(mats)]
    return C

def check(p,H,M):
    assert M>2*p and gcd(M,H)==1 and (M-p-1)*H-2*M>max(M,H)
    assert H<=16 and p<=15 and comb(H+p-1,p)<=4096
    a=H*pow(M,-1,P)%P
    n=H-1
    # V=U^a turns the same quotient into the one defined by requiring
    # V^(1/a) to have degree at most p. These substitutions are inverse
    # formal series maps, so we can work with the shorter variable list.
    S,G=blocks(n,p,a) if p<=n else blocks(p,n,pow(a,-1,P),swap=True)
    C=centered(H,S,G)
    D=S[-1].stop
    beta=comb(H+p-2,p)
    root=p*max(6,H)+2
    # Share product prefixes across both lists after sorting by weight.
    lists=[]
    words={()}
    for k in [root,root+1]:
        L=[]
        for z in combinations_with_replacement([0]+list(range(3,H+1)),p):
            b=[j for i in z for j in ([3,3] if i==3 else [i] if i else [])]
            b+=[3]*((k-sum(b))%2)
            b+=[2]*((k-sum(b))//2)
            t=tuple(sorted(b))
            assert sum(t)==k and t.count(3)//2+sum(i>=4 for i in t)<=p
            L.append(t)
            for i in range(1,len(t)+1): words.add(t[:i])
        assert len(set(L))==len(L)==beta
        lists.append(L)
    # Removing the last j always goes to a smaller or equal final index.
    idx={t:i for i,t in enumerate(sorted(words))}
    vectors=zeros(len(words),D)
    vectors[0,0]=1
    for j in range(2,H+1):
        for count in range(1,max(t.count(j) for t in words)+1):
            group=[t for t in words if t and t[-1]==j and t.count(j)==count]
            if not group: continue
            from_rows=[idx[t[:-1]] for t in group]
            to_rows=[idx[t] for t in group]
            U=vectors[from_rows,:]
            for source,target,matrix in C[j]:
                vectors[to_rows,target]=U[:,source]@matrix%P
    for k,L in enumerate(lists,root):
        rank=nmod_mat(vectors[[idx[t] for t in L],:].tolist(),P).rank()
        assert rank==beta,(p,H,M,k,beta,rank)
        print(p,H,M,k,D,beta,rank,flush=True)

if __name__=="__main__":
    print("p H M weight rectangle expected rank")
    for p,H in PAIRS:
        for M in range(2*p+1,p*max(6,H)-2*p+1):
            if gcd(M,H)==1 and (M-p-1)*H-2*M>max(M,H):
                check(p,H,M)
