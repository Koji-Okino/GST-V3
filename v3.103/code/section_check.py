"""Reconstruct the degree-eight matrix from lifted.py and verify a nonzero
maximal minor by ordinary row operations on signed 32-bit arrays. No use of
the packed elimination routine, its monomial order, or its rank result.
"""
import limit
from lifted import (quads, I0, L0, h, j, r, p, n, o, f, i, l, a, b, Q, P,
                    la, R, deg)
import numpy as np


def powers(total, k=6):
    if k==1:
        yield (total,)
        return
    for x in range(total+1):
        for v in powers(total-x,k-1):
            yield (x,)+v


def build():
    u,e,v,w,g,z=quads
    i0=w-u+I0
    l0=u-v+L0
    i1=1+i+i0
    rows=[g,z,2*e+v+w-u,e,r*r*Q-la*l0,2*(h-r)*l0-r*Q*l,
          p*p*P+la*i1, 2*(j+2-p)*i1-p*P*(i+2)]
    cols={v:k for k,v in enumerate(powers(8))}
    slots=[R.gens.index(x) for x in [h,j,r,p,n,o]]
    out=[]
    for source,d in zip(rows,[2]*3+[3]*5):
        t=source.compose(I0,i0).compose(L0,l0)
        assert deg(t)==d
        # Restrict directly in the original coordinates, then extract top terms.
        for x,y in [(a,f-h-l-n+o),(b,f-1-i-j+n-o),(f,-j-n-o+p),
                    (i,h-j-n+o+p),(l,-h-j-o-r)]:
            t=t.compose(x,y)
        terms=[]
        for m,c in t.items():
            if sum(m)<d:continue
            exp=tuple(m[j] for j in slots)
            assert sum(exp)==d and c==int(c)
            terms.append((exp,int(c)))
        for v in powers(8-d):
            row=np.zeros(len(cols),dtype=np.int32)
            for x,c in terms:
                row[cols[tuple(a+b for a,b in zip(v,x))]]=c
            out.append(row)
    return np.asarray(out)


def check(M,prime):
    A=M%prime
    nr,nc=A.shape
    assert nr>=nc and prime**2<2**31
    product=1
    k=0
    for col in range(nc):
        possible=np.flatnonzero(A[k:,col])
        if not len(possible): continue
        if possible[0]:
            t=k+possible[0]
            A[[k,t]]=A[[t,k]]
        pivot=int(A[k,col])
        product=product*pivot%prime
        A[k,col:]=A[k,col:]*pow(pivot,-1,prime)%prime
        # Every product is at most (prime - 1)^2 before reduction.
        ids=k+1+np.flatnonzero(A[k+1:,col])
        for start in range(0,len(ids),128):
            j=ids[start:start+128]
            A[j,col:]=(A[j,col:]-A[j,col,None]*A[k,col:])%prime
        k+=1
    assert product and np.all(A[k:]==0)
    assert k==({101:1287,103:1285,107:1287}[prime])
    if k==nc:assert np.all(np.tril(A[:nc])==np.eye(nc,dtype=np.int32))
    print('Modulus',prime,'rank',k,'pivot product',product)


if __name__=='__main__':
    M=build()
    assert M.shape==(2646,1287)
    print('Matrix shape',M.shape)
    for prime in [101,103,107]:
        check(M,prime)
