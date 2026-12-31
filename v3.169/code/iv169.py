"""Degree 29, row IV. Weighted Macaulay rank by dual recursion."""
import limit
import os
import sys
from collections import defaultdict
from functools import lru_cache
for key in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS", "BLIS_NUM_THREADS"):
    os.environ[key] = "1"
import numpy as np
import flint as f
import itertools as it
p=10007
assert f.fmpz(p).is_prime()

# Lists store coefficients in ascending powers of t.
ctx=f.nmod_mpoly_ctx.get(('a','c','s','b','v'),p)
a,c,s,b,v=ctx.gens()
one=ctx.constant(1)
zero=ctx.constant(0)
def inv(c): return pow(c,-1,p)
def plus(x,y):
    return [(x[i] if i<len(x) else zero)+(y[i] if i<len(y) else zero) for i in range(max(len(x),len(y)))]
def scale(x,k): return [c*k for c in x]
def mul(x,y):
    z=[zero]*(len(x)+len(y)-1)
    for i,l in enumerate(x):
        for j,r in enumerate(y):z[i+j]=z[i+j]+l*r
    return z
def diff(x): return [i*x[i] for i in range(1,len(x))]
def add(*args):
    x=[]
    for y in args:x=plus(x,y)
    return x
def prod(*args):
    x=[one]
    for y in args:x=mul(x,y)
    return x
e=(40*(a-c)-1)*inv(2)
d=b-(s+e*(a+c))*inv(40)
T=[zero,one];B1=[one,a,b];B2=[one,c,d]
U1=[40*a-e,40*b]
U2=[40*c+e,40*d]
Q=add(mul(U1,B2),scale(mul(U2,B1),-1))
assert Q[0]==1 and Q[1]==40*(b-d)-e*(a+c) and Q[2]==-e*(b+d) and not Q[3]
Q=[one,s,v]
def F(B,U):
    return add(scale(mul(B,Q),-38),prod(T,U,Q),scale(prod(T,B,diff(Q)),-1))
X=mul(F(B1,U1),B2)
N=add(scale(prod(X,add(Q,scale(mul(T,diff(Q)),2))),3),scale(prod(T,diff(X),Q),-3),scale(mul(F(B1,U1),F(B2,U2)),2))
assert N[0]==2774 and not any(N[7:]),N
def op(k):
    """Coefficients of the operator applied to t^k, divided by t^k."""
    def V(B,U):
        return add(scale(mul(B,Q),70-6*k),scale(prod(T,B,diff(Q)),-10),prod(T,U,Q))
    v=V(B1,U1)
    z=V(B2,U2)
    q=mul(B2,v)
    left=[v*(6*(k+i)) for i,v in enumerate(q)]
    right=add(scale(mul(Q,Q),38),prod(T,Q,diff(Q)),mul(U1,z),scale(mul(U2,v),2))
    return add(left,scale(mul(T,right),-1))
L=[op(k) for k in range(16)]
assert all(len(h)==7 and h[0]==6*k*(70-6*k) for k,h in enumerate(L))
S=[one]
eq=[]
for k in range(1,20):
    r=sum(L[j][k-j]*S[j] for j in range(max(0,k-6),len(S)))
    if k<=15:
        assert L[k][0]==6*k*(70-6*k)
        S.append(-r*inv(6*k*(70-6*k)))
    else:eq.append(r)
def wt(t):return sum(t)+sum(t[3:])

@lru_cache(None)
def mon(w,r):
    if r==0:return [()] if w==0 else []
    d=1 if r<=3 else 2
    return [e+(i,) for i in range(w//d+1) for e in mon(w-i*d,r-1)]
def mons(m):return mon(m,5)
R=[one]
for j in range(1,4):
    R.append((N[j]*inv(2774)-sum(R[i]*R[j-i] for i in range(1,j)))*inv(2))
eqs=[v+e*(b+d)]+add(N,scale(mul(R,R),-2774))[4:7]+eq
dct=[g.to_dict() for g in eqs]
wt0=[max(map(wt,D)) for D in dct]
assert wt0==[3,4,5,6,16,17,18,19]

print("Eight equation weights:", *wt0)
# All matrix operations are on integer residues. Use --int64 for signed
# integer storage and products throughout. By default, binary64 stores
# exactly the same integers to use fast products. Each dot product has
# at most 2500 summands in [0,(p-1)^2]. Even the absolute sum in a
# difference of two products is below 2**39. Remainders always use int64.
assert 5000*p*p < 2**39 and np.finfo(np.float64).nmant == 52
assert sys.argv[1:] in ([], ["--int64"])
dtype = np.int64 if "--int64" in sys.argv else np.float64

def dot(A,B):
    assert A.shape[1] == B.shape[0] and A.shape[1] <= 2500
    if dtype == np.int64:
        return np.ascontiguousarray(A) @ np.asfortranarray(B)
    return A @ B

def zeros(size):
    return np.zeros(size, dtype=dtype)

def eye(n):
    return np.eye(n, dtype=dtype)

def red(A):
    return (A.astype(np.int64,copy=False)%p).astype(dtype,copy=False)

def solve(A):
    """Block Gaussian elimination. Return free indices and a kernel basis.
    Pivot rows select an invertible minor in the first block. Solve for
    the pivot columns, then recurse on the Schur complement.
    """
    # A@Y=0, Y[free,:]=I
    nr,nc=A.shape
    assert max(nr,nc)<=2500
    if nr==0:return list(range(nc)),eye(nc)
    if nc==0:return [],zeros((0,0))
    B=A[:,:96].copy()
    rs=[]; cs=[]
    for j in range(B.shape[1]):
        nz=np.flatnonzero(B[:,j])
        if not len(nz):continue
        i=nz[0]
        val=pow(int(B[i,j]),-1,p)
        v=red(B[i,j:]*val)
        B[:,j:]=red(B[:,j:]-B[:,j,None]*v[None,:])
        rs.append(i);cs.append(j)
    if not cs:
        k=B.shape[1]
        free,W=solve(A[:,k:])
        Y=zeros((nc,k+len(free)))
        Y[:k,:k]=eye(k)
        Y[k:,k:]=W
        return list(range(k))+[j+k for j in free],Y
    used=set(cs);other=[j for j in range(nc) if j not in used]
    I=f.nmod_mat(A[rs][:,cs].astype(np.int64).tolist(),p).inv()
    F=np.array(I.tolist(),dtype=np.int64).astype(dtype)
    X=red(dot(F, A[rs][:,other]))
    rem=np.delete(A,rs,axis=0)
    H=red(rem[:,other]-dot(rem[:,cs], X))
    Z=H[np.any(H,axis=1)];del H,rem,A;unused,W=solve(Z)
    Y=zeros((nc,len(unused)))
    Y[other,:]=W
    Y[cs,:]=red(-(dot(X, W)))
    return [other[i] for i in unused],Y

# Homogenize with z. A degree-w vector assigns values to monomials.
# D[w,j] restricts a functional to multiples of variable j. Coordinates
# first parametrize the kernel of D[w,0] (dimension high[w]), then
# select[w] picks inherited coordinates from the z restriction.
wtvar=[1,1,1,1,2,2]   # z,a,c,s,b,v

@lru_cache(None)
def layer(w):return {e:i for i,e in enumerate(e for e in mons(w) if wt(e)==w)}
def drop(e):
    j=next(i for i,r in enumerate(e) if r)
    v=list(e);v[j]-=1
    return j+1,tuple(v)
D={}
high={0:1}
select={0:[]}
h={0:1}
top={0:eye(1)}

for w in range(1,35):
    active=[j for j,dj in enumerate(wtvar) if dj<=w]
    nr=h[w-1]
    start=0
    at={}
    for j in active[1:]:
        width=high[w-wtvar[j]]
        at[j]=slice(start,start+width)
        start+=width
    nc=nr+start
    # The z restriction starts free. For each variable j>0, its overlap
    # with z determines all but high[w-wtvar[j]] of its coordinates.
    B={}
    rows=[]
    for j in active[1:]:
        m=w-wtvar[j]
        prev=D[w-1,j] if m else zeros((0,nr))
        B[j]=prev[select[m]]
        if not m:continue
        missing=np.setdiff1d(np.arange(h[m-1]),select[m])
        if not len(missing):continue
        L=D[m,0][missing]
        R=zeros((len(missing),nc))
        R[:,at[j]]=L[:,:high[m]]
        R[:,start:]=dot(L[:,high[m]:], B[j])-prev[missing]
        rows.append(red(R))
    def form(j,L):
        m=w-wtvar[j]
        R=zeros((len(L),nc))
        R[:,at[j]]=L[:,:high[m]]
        R[:,start:]=dot(L[:,high[m]:], B[j])
        return R
    # Differences on other overlaps already vanish on multiples of z.
    # Checking their first high[l] coordinates therefore suffices.
    for j,k in it.combinations(active[1:],2):
        l=w-wtvar[j]-wtvar[k]
        if l<0 or high[l]==0:continue
        R=form(j,D[w-wtvar[j],k][:high[l]])-form(k,D[w-wtvar[k],j][:high[l]])
        rows.append(red(R))
    # Direct equations of weight w. Lower terms carry powers of z.
    for G,m in zip(dct,wt0):
        if w!=m:continue
        C=defaultdict(dict)
        for e,v in G.items():
            if wt(e)<w: C[0,wt(e)][e]=int(v)
            else:
                j,b=drop(e)
                C[j,wt(b)][b]=int(v)
        R=zeros((1,nc))
        for (j,l),coeff in C.items():
            v=zeros((1,len(layer(l))))
            for e,k in coeff.items():v[0,layer(l)[e]]=k
            assert v.shape[1]<=2500
            z=red(dot(v, top[l]))
            if j==0:
                for t in range(l+1,w):z=red(dot(z, D[t,0]))
                R[:,start:]=red(R[:,start:]+z)
            else:R=red(R+form(j,z))
        rows.append(R)
    A=np.vstack(rows) if rows else zeros((0,nc))
    free,Y=solve(A)
    assert not np.any(red(dot(A, Y)))
    assert np.array_equal(Y[free],eye(len(free)))
    h[w]=len(free)
    high[w]=sum(i<start for i in free)
    select[w]=[i-start for i in free if i>=start]
    D[w,0]=Y[start:]
    for j in active[1:]:
        D[w,j]=np.vstack([Y[at[j]],red(dot(B[j], Y[start:]))])
    # Evaluate the monomials without z for later direct equations.
    if w<max(wt0):
        top[w]=zeros((len(layer(w)),h[w]))
        for j in active[1:]:
            group=[(i,layer(w-wtvar[j])[drop(e)[1]]) for e,i in layer(w).items() if drop(e)[0]==j]
            if group:
                x,y=zip(*group)
                top[w][list(x)]=red(dot(top[w-wtvar[j]][list(y)], D[w,j]))
    for j in range(1,6):D.pop((w-3,j),None)

assert list(h.values()) == [
    1, 4, 12, 27, 53, 91, 143, 207, 282, 364, 451, 540, 630, 720, 810, 900,
    989, 1075, 1153, 1216, 1254, 1257, 1216, 1126, 987, 805, 592, 365, 159,
    84, 61, 40, 19, 4, 0,
]

def count(w):
    # Split off the total exponent j of b,v and count z,a,c,s.
    return sum((j+1)*(w-2*j+1)*(w-2*j+2)*(w-2*j+3)//6 for j in range(w//2+1))

ncols = count(34)
nrows = sum(count(34-u) for u in wt0)
assert (nrows, ncols) == (382725, 163932)
print("Nullities at weights 28 through 34:", *[h[k] for k in range(28, 35)])
print("Weight 34:", nrows, "rows,", ncols, "columns, full column rank modulo", p)
