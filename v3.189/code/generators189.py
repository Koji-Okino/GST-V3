"""Rational kernel check in S_M through the predicted last generator.
Compute the truncated node kernel and its span modulo all lower weights
and all coefficients of the second tail. No Q or C formulas are used.
"""
from pathlib import Path
from runpy import run_path
from math import prod, factorial, gcd
from collections import Counter
from functools import cache
from flint import fmpq as Q
run_path(str(Path(__file__).resolve().with_name('limit.py')))


def axpy(A,c,B):
    for m,b in B.items():
        v=A.get(m,0)+c*b
        if v: A[m]=v
        elif m in A: del A[m]


def insert(piv,u,w):
    while u:
        j=max(u)
        if j not in piv:
            a=u[j]
            piv[j]=({t:v/a for t,v in u.items()},{t:v/a for t,v in w.items()})
            return None
        c=-u[j]
        A,B=piv[j]
        axpy(u,c,A)
        axpy(w,c,B)
    return w


@cache
def basis(n,m):
    if not n: return [()]
    return [a+(j,) for j in range(1,min(m,n)+1) for a in basis(n-j,j)]


def mult(a,b):
    return tuple(sorted(a+b))


def choose(c,n):
    return prod((c-j for j in range(n)),start=Q(1))/factorial(n)


def weights(H,M,i,boundary=False):
    D=M-i
    assert gcd(H,M)==1 and H>=(2*min(i,D) if boundary else 2*i+2) and H*M>(i+1)*H+2*M
    if M<=2*i:
        predicted=sorted(j+k for j in range(i+1,M+1) for k in range(j,M+1))
    else:
        L=min(M+i+1,H+2*i)
        predicted=sorted(list(range(2*i+2,L+1))+
                         [j+k for j in range(i+2,2*i+2) for k in range(j,2*i+2)])
    if boundary and M>=2*i+1:
        if H==2*i+1 and M<3*i+1:
            predicted.remove(4*i+2)
        if H==2*i:
            predicted.remove(4*i+2)
            if M<3*i:
                predicted.remove(4*i+1)
    stop=max(predicted)
    if boundary:
        stop=max(stop,4*i+2 if M>=2*i+1 else 2*M)
    # In A[v] use U=(1-vz)^(-c) sum b_j z^j through degree i.
    # After multiplication by (1-vz)^c keep v-degree at most D.
    c=Q(M,H)
    U=[]
    for j in range(1,M+1):
        row={}
        for l in range(max(0,j-D),min(i,j)+1):
            coeff=(-1)**(j-l)*sum(choose(-c,k-l)*choose(c,j-k) for k in range(l,min(i,j)+1))
            if coeff: row[(j-l,(l,) if l else ())]=coeff
        U.append(row)
    @cache
    def image(t):
        if not t: return {(0,()):Q(1)}
        out={}
        for (l,a),x in image(t[:-1]).items():
            for (k,b),y in U[t[-1]-1].items():
                if k+l<=D:
                    axpy(out,x*y,{(l+k,mult(a,b)):Q(1)})
        return out
    kern=[]
    seen=[]
    for n in range(stop+1):
        pv={}
        rel=[]
        for t in basis(n,M):
            z=insert(pv,image(t).copy(),{t:Q(1)})
            if z is not None: rel.append(z)
        span={}
        for j in range(1,min(n,M)+1):
            for r in kern[n-j]:
                insert(span,{mult((j,),a):v for a,v in r.items()},{})
        for j in range(H+1,n+1):
            pol={a:choose(1/c,len(a))*factorial(len(a))/prod(factorial(q) for q in Counter(a).values()) for a in basis(j,M)}
            for t in basis(n-j,M):
                insert(span,{mult(t,a):v for a,v in pol.items()},{})
        k=len(span)
        for r in rel: insert(span,r.copy(),{})
        seen += [n]*(len(span)-k)
        kern.append(rel)
    assert seen==predicted, (H,M,i,seen,predicted)
    print(H,M,i,*seen,flush=True)
    image.cache_clear()
    return len(seen)


if __name__=='__main__':
    cases=[(5,7,1),(9,4,2),(7,5,2),(6,7,2),(7,9,2),
           (11,5,3),(11,6,3),(8,7,3),(8,9,3),(9,11,3),
           (13,6,4),(11,8,4),(10,9,4),(10,11,4)]
    print('H M i weights')
    count=sum(weights(*x) for x in cases)
    print(len(cases),'examples',count,'minimal generator weights verified')
