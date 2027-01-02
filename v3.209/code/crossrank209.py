"""Check Theorem 4 using explicit monomial relations over F_32003.

We represent the smaller of the two formal series U, U^a by its coefficients.
Every homogeneous relation is added as a tail coefficient times an unrestricted
monomial, using the multinomial expansion. The centered operators are computed
by binomial expansion before reduction in each grade. Enumeration of products
uses ordinary exponents satisfying (26). All weights through np are used.
Each binary64 dot product sums at most 1200 products of residues in
[0,32003). Accumulating the first set of products across up to 15 input
degrees is exact as well, since 15*1200*32003**2 < 2**53. Reductions
use integer-valued inputs. Final row reductions use FLINT over F_32003.
"""
from pathlib import Path
from runpy import run_path
BASE=Path(__file__).resolve().parents[1]
run_path(str(BASE / "code/limit.py"))
import os
os.environ["OPENBLAS_NUM_THREADS"]="1"
os.environ["OMP_NUM_THREADS"]="1"
from functools import lru_cache
from math import gcd, comb, factorial
from itertools import combinations_with_replacement
import numpy as np
from flint import nmod_mat
P=32003
assert all(P%d for d in range(2,180)) and 15*1200*P**2 < 2**53

@lru_cache(None)
def mons(r,w):
    if w==0:return (0,)
    if r==0 or w<0:return ()
    # Use 6 bits per exponent. Adding packed codes multiplies monomials.
    return mons(r-1,w)+tuple(u+(1<<(6*(r-1))) for u in mons(r,w-r))

@lru_cache(None)
def codes(r,w):
    return np.array(mons(r,w),dtype=np.int64)

def expansion(r,a,w):
    values=[]
    for u in mons(r,w):
        exps=[(u>>(6*j))&63 for j in range(r)]
        v=1
        for i in range(sum(exps)):v=v*(a-i)%P
        for e in exps:v=v*pow(factorial(e),-1,P)%P
        values.append(v)
    return np.asarray(values,dtype=np.int64)

@lru_cache(None)
def dimensions(n,p):
    return np.bincount([sum(t) for t in combinations_with_replacement(range(n+1),p)])

def quotient(r,s,tail,w):
    # Macaulay matrix in the polynomial ring on generators of weights 1,...,r.
    basis=codes(r,w)
    num=len(basis)
    dim=int(dimensions(s,r)[w])
    rel_weights=range(s+1,min(s+r,w)+1)
    if not rel_weights:
        assert dim==num<=1200
        return basis,np.eye(num)
    count=sum(len(mons(r,w-j)) for j in rel_weights)
    A=np.zeros((count,num),dtype=np.int64)
    i=0
    for j in rel_weights:
        X=codes(r,w-j)
        idx=np.searchsorted(basis,X[:,None]+codes(r,j))
        A[np.arange(i,i+len(X))[:,None],idx]=tail[j]
        i+=len(X)
    R,rank=nmod_mat(A.tolist(),P).rref()
    assert rank+dim==num<=1200
    rref=np.array(R.tolist()[:rank],dtype=np.int64)
    piv=np.argmax(rref!=0,axis=1)
    free=np.setdiff1d(np.arange(num),piv)
    assert len(free)==dim
    B=np.zeros((num,dim))
    B[piv]=(-rref[:,free])%P
    B[free]=np.eye(dim)
    return basis[free],B

def centered(p,H,tail):
    # C_j = sum_i binom(H-i,j-i) R_i ((1-F_1)/H)^(j-i)
    n=H-1
    r=min(n,p)
    if p<=n:F=tail[:n+1]
    else:F=[np.array([int(t==(0 if i==0 else 1<<(6*(i-1)))) for t in mons(r,i)]) for i in range(n+1)]
    h=pow(H,-1,P)
    T=[np.zeros((H-1,len(mons(r,w))),dtype=np.int64) for w in range(H+1)]
    for j in range(2,H+1):
        for i in range(j+1):
            m=j-i
            a=comb(H-i,m)*pow(h,m,P)%P
            for h1 in range(m+1):
                b=a*comb(m,h1)*pow(-int(F[1][0]),h1,P)%P
                for u in (i,i-1):
                    if 0<=u<=n:
                        target=np.searchsorted(codes(r,u+h1),codes(r,u)+h1)
                        T[u+h1][j-2,target]+=b*F[u]*(1 if u==i else -1)
    return [(x%P).astype(float) for x in T]

def words(p,H,k):
    def rec(index,weight,left):
        if index==2:
            if weight>=0 and weight%2==0:yield (2,)*(weight//2)
            return
        for d in range(1+min(weight//index,left if index>3 else 2*left+1)):
            for t in rec(index-1,weight-index*d,left-(d if index>3 else d//2)):
                yield (index,)*d+t
    return list(rec(H,k,p))

def test(p,H,M):
    n=H-1
    r,s=sorted((n,p))
    a=(H*pow(M,-1,P) if p<=n else M*pow(H,-1,P))%P
    T=[expansion(r,a,w) for w in range(r+s+1)]
    C=centered(p,H,T)
    beta=comb(n-1+p,p)
    sizes=dimensions(n,p)
    offsets=np.cumsum([0]+list(sizes))
    bound=n*p
    D=offsets[bound+1]
    assert D<1200 and bound<=40 and H<=14
    ops=np.zeros((H-1,D,D))
    B=[]
    for w in range(bound+1):
        x,R=quotient(r,s,T,w)
        B.append(x)
        for d in range(min(H,w)+1):
            current=B[w-d]
            ids=np.searchsorted(codes(r,w),current[:,None]+codes(r,d))
            # product with an unreduced C_j, expressed in free columns
            ops[:,offsets[w-d]:offsets[w-d+1],offsets[w]:offsets[w+1]]=(C[d]@R[ids,:]).transpose(1,0,2)
    assert ops.min()>=0 and ops.max()<2**53
    ops%=P
    k0=p*max(6,H)+2
    sets=[words(p,H,k) for k in (k0,k0+1)]
    # Work upwards from common low index suffixes.
    pool={t[i:] for L in sets for t in L for i in range(len(t)+1)}
    index={x:i for i,x in enumerate(sorted(pool))}
    V=np.zeros((len(pool),D))
    V[index[()],0]=1
    for j in range(2,H+1):
        for l in range(1,max(t.count(j) for t in pool)+1):
            L=[t for t in pool if t and t[0]==j and t.count(j)==l]
            if not L:continue
            V[[index[t] for t in L]]=(V[[index[t[1:]] for t in L]]@ops[j-2])%P
    assert np.array_equal(V,V.astype(np.int64))
    ranks=[]
    for L in sets:
        assert len(L)==beta
        W=V[[index[t] for t in L]].astype(np.int64)
        ranks.append(nmod_mat(W.tolist(),P).rank())
    return p,H,M,bound,D,beta,*ranks
def checked(x):
    out=test(*x)
    assert out[-1]==out[-2]==out[-3],out
    return out

def needed():
    return [(p,H,M)
        for p in range(3,11)
        for H in range((9,7,6,5,5,5,5,5)[p-3],(14,10,8,6,6,5,5,5)[p-3]+1)
        for M in range(2*p+1,p*(max(H,6)-2)+1)
        if gcd(M,H)==1 and (M-p-1)*H>max(3*M,2*M+H)]


if __name__=='__main__':
    tasks=needed()
    assert len(tasks)==len(set(tasks))==197
    assert sum(M<=p*(max(H,6)-2)-2 for p,H,M in tasks)==172
    original=(BASE/'results/ranks209.log').read_text(encoding='ascii').splitlines()[1:]
    rows=[]
    grades=0
    print('p H M top rectangle beta rank_K0 rank_K0_plus_1')
    for task in tasks:
        result=checked(task)
        print(*result,flush=True)
        p,H,M,top,D,beta,r0,r1=result
        assert D==comb(H+p-1,p)
        grades+=top+1
        for offset,rank in enumerate((r0,r1)):
            rows.append((p,H,M,p*max(H,6)+2+offset,D,beta,rank))
    assert grades==6484 and len(rows)==394
    assert sorted(rows)==sorted(tuple(map(int,x.split())) for x in original)
    print('Agreement with ranks209 at 394 ranks across 197 triples and 6484 grades.')
