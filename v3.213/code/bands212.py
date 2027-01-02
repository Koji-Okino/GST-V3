"""Shared polynomial and determinant routines extracted from GST v3.212, bands212.py."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).with_name('limit.py').resolve()))
from flint import fmpz_mat
from collections import Counter
from fractions import Fraction

from math import prod,gcd,comb,isqrt
from flint import fmpz_mpoly_ctx, nmod_mat
ctx=fmpz_mpoly_ctx.get(['N','y'])
N,y=ctx.gens()
one=N*0+1
def fall(x,n):
    assert n>=0,n
    return prod((x-i for i in range(n)),start=one)
def parts(t,hi,lo=1):
    if t==0: yield ()
    elif t>0:
        for j in range(lo,min(t,hi)+1):
            for a in parts(t-j,hi,j): yield (j,)+a

# Selected subset: at most n exceptional slots, v fixed fours.
def prof(u,H,n=999):
    for x in range(u+1):
        for D in range(x//2+1):
            for p in parts(x-2*D,H-4):
                for v in range(1+(u-x)//4):
                    z=u-x-4*v
                    if z==1: continue
                    for L in [len(p)+D]:
                        if L<=n and v+L<=n: yield (z%2,(z-3*(z%2))//2,D,p,v)
def scols(t,H,n=999):
    return [(j,tuple(i+2 for i in a)) for j in range(t//2+1) for i in range(t-2*j+1) for a in parts(i,H-2) if len(a)<=n+j]
def tests(u,H,n=999):
    return list(prof(u,H,n))
def dim(delta,H,eta,n=999):
    t=delta-eta-1
    x=len(scols(t,H,n))
    b=len(scols(t-H+3,H,n-1))
    pi=sum(len(list(parts(delta-i-j,H,2))) for j in range(2,min(H,delta+1)) for i in range(1,j))
    return x-b-pi
def make(test):
    f3,f2,D,p,v=test
    fixed=(2,)*f2+(3,)*f3+(4,)*v
    extra=[((3,3),(2,2,2))]*D+[((4+j,),(2,2+j)) for j in p]
    return fixed,extra

# Polynomial continuation after clearing the denominators.
def row(test,cols,u,make=make):
    fixed,extra=make(test)
    assert sum(fixed)+sum(sum(a)-4 for a,b in extra)==u
    L=len(extra)
    F=len(fixed)+sum(len(i[0])-1 for i in extra)
    x=y-F
    J=max(j for j,c in cols)
    K=J
    assert all(j+len(c)-c.count(3)<=K for j,c in cols)
    out=[0*one for _ in cols]
    bitset=[]
    def sub(prefix,U,cur):
        if not U:
            bitset.append((prefix,cur));return
        (a,b),*U=U
        sub(prefix,U,cur+a)
        sub(prefix+1,U,cur+b)
    sub(0,extra,fixed)

    for (l,parts),num in Counter(bitset).items():
        m=2*(F+l)-parts.count(2)
        assert parts.count(3)<=m<=u
        for r in range(J+1):
            s=x+r
            factor=num*fall(x+J,J-r)*fall(x-N+r-1,r)*fall(s,l)*fall(N-s,L-l)*fall(2*y+2*r-m,u+2*r-m)
            for i,(j,c) in enumerate(cols):
                if r>j:continue
                f=prod(fall(parts.count(z)+(N-L-s+l if z==4 else 0),c.count(z)) for z in set(c))
                if f:
                    out[i]+=(-1)**r*comb(j,r)*factor*f*fall(2*y-N+K,K+m+j-len(c)-2*r)
    return out
def ev(a,n,b,P):return sum(int(c)*pow(n,r,P)*pow(b,s,P) for (r,s),c in a.to_dict().items())%P
def piv(A):
    A,r=A.rref()
    return [next(j for j in range(A.ncols()) if A[i,j]) for i in range(r)]
def get(delta,eta,H,n=999):
    t=delta-eta-1;u=delta-2*eta
    cols=scols(t,H,n)
    ts=tests(u,H,n)
    A=[row(t0,cols,u) for t0 in ts]
    return cols,ts,A

# Extract row and column contents and condense a sparse pivot.
def simpledet(A):
    den=[]
    poly=[]
    sg=1
    A=[r[:] for r in A]
    while len(A)>1:
        for step in range(2):
            for i,r in enumerate(A):
                g=next(x for x in r if x)
                for x in r:
                    if x:
                        g=g.gcd(x)
                        if g==1:break
                if g!=1:
                    poly.append(g)
                    A[i]=[x//g for x in r]
                    assert all(g*u==v for u,v in zip(A[i],r))
            A=list(map(list,zip(*A)))
        n=len(A)
        ex=[sum(bool(z) for z in r) for r in A]
        ey=[sum(bool(z) for z in r) for r in zip(*A)]
        _,i,j=min(((ex[i]-1)*(ey[j]-1)+v.total_degree(),i,j) for i,r in enumerate(A) for j,v in enumerate(r) if v)
        if i:A[0],A[i]=A[i],A[0];sg=-sg
        if j:
            for r in A:r[0],r[j]=r[j],r[0]
            sg=-sg
        f=A[0][0]
        if f!=1:den.append((f,n-2))
        A=[[f*u-v*r[0] for u,v in zip(r[1:],A[0][1:])] for r in A[1:]]
    poly.append(sg*A[0][0])
    fs={}
    m=Counter()
    k=Fraction(1)
    for r,u in [(r,1) for r in poly]+[(r,-u) for r,u in den if u]:
        a,b=r.factor()
        k*=Fraction(int(a))**int(u)
        z=one*int(a)
        for q,j in b:
            z*=q**int(j)
            fs[str(q)]=q
            m[str(q)]+=int(j)*int(u)
        assert z==r
    assert k.denominator==1 and min(m.values(),default=0)>=0
    return int(k),[(fs[z],m[z]) for z in sorted(m) if m[z]]

def specialize(a,n,h,e,D):
    # None denotes a free parameter. For fixed h scale every entry by h^D.
    if n is not None:
        return a.subs({'N':n})
    if h is None:
        return a
    out=Counter()
    for (i,j),c in a.to_dict().items():
        i,j=int(i),int(j)
        for r in range(0 if e else j,j+1):
            out[(i+r,0)]+=int(c)*comb(j,r)*2**r*(-e)**(j-r)*h**(D-j)
    return ctx.from_dict(dict(out))


def linear_roots(f,axis):
    assert f and f.degrees()[1-axis]<=0
    a,b=f.factor()
    q=one*int(a)
    roots=[]
    for g,i in b:
        q*=g**int(i)
        if g.total_degree()==1:
            roots.append(-Fraction(int(g(0,0)),int(g(1,1)-g(0,0))))
    assert q==f
    return roots


def admissible(n,h,e):
    M=2*n-e
    return gcd(M,h)==1 and (M-3)*h-2*M>max(M,h)


def modular(A,n,h,e):
    P=10009
    b=53 if n is None else n
    c=313 if h is None else ((2*b-e)*pow(h,-1,P))%P
    return nmod_mat([[ev(a,b,c,P) for a in r] for r in A],P)

