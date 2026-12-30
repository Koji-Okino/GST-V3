"""Independent rational calculation of the weight-nine exchange for i=2,H=4,M=7.
Use (33) to substitute directly in A[v]/(v^6). No lifted identity is used.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from fractions import Fraction as Q
from collections import Counter
from math import factorial, prod

def choose(a,n):
    return prod((a-l)/(l+1) for l in range(n))

def parts(n,cap=7):
    if n==0:
        yield ()
    for j in range(1,min(n,cap)+1):
        for tail in parts(n-j,j):
            yield tail+(j,)

def add(u,v,scalar=1):
    for key,t in v.items():
        z=u.get(key,0)+scalar*t
        if z:
            u[key]=z
        else:
            u.pop(key,None)

def product(p,q):
    r={}
    for m,a in p.items():
        for n,b in q.items():
            if m[2]+n[2]<=5:
                add(r,{tuple(i+j for i,j in zip(m,n)):a*b})
    return r

def nullspace(vectors):
    piv={}
    for j,vec in enumerate(vectors):
        v,coeff=vec.copy(),{j:Q(1)}
        while v:
            key=max(v)
            if key not in piv:
                piv[key]=v,coeff
                break
            u,b=piv[key]
            scale=-v[key]/u[key]
            add(v,u,scale)
            add(coeff,b,scale)
        else:
            yield coeff

def check():
    # b_j = [z^j] (1-vz)^c trunc_{<=2}((1+b1 z+b2 z^2)(1-vz)^(-c))
    c=Q(7,4)
    b={}
    beta={}
    for j in range(1,10):
        b[j]={}
        for l in range(min(2,j)+1):
            coeff=(-1)**(j-l)*sum(choose(-c,h-l)*choose(c,j-h) for h in range(l,min(2,j)+1))
            if not l:
                beta[j]=coeff  # b1=b2=0, v=1 before truncation
            if j-l<=5 and coeff:
                b[j][(int(l==1),int(l==2),j-l)]=coeff
    def image(f):
        out={}
        for m,r in f.items():
            p={(0,0,0):r}
            for j in m:
                p=product(p,b[j])
            add(out,p)
        return out
    cols=[]
    for j in range(5,10):
        for m in parts(9-j):
            col={}
            for n in parts(j):
                fac=prod(factorial(x) for x in Counter(n).values())
                col[tuple(sorted(m+n))]=choose(1/c,len(n))*factorial(len(n))/fac
            cols.append(col)
    assert len(cols)==12 and not list(nullspace(cols))
    relation,=nullspace(map(image,cols))
    f={}
    for j,r in relation.items():
        add(f,cols[j],r)
    # Normalize the bare w9 term to 9, then Q9 has coefficient 9a
    # before truncation, and C45 has b4*b5 coefficient one by convention.
    f={m:x*9/relation[11] for m,x in f.items()}
    assert not image(f)
    # Lower relations vanish on b_j=beta_j: Q6,Q7 are untruncated,
    # and the only higher possible lower-weight equation is multiplied
    # by b1. The normalized Q9 evaluates to -beta9 after truncation.
    val=sum(x*prod(beta[j] for j in m) for m,x in f.items())
    coords=-val/beta[9], f[(4,5)]
    assert coords==(Q(36,7),Q(-36,49))
    print('i=2 H=4 M=7, weight 9: 12 columns, image rank 11')
    print('Coordinates with unit leading monomials Q9, C45:',*coords)

if __name__=='__main__':
    check()
