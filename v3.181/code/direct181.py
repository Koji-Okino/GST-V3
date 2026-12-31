"""Finite rational checks of the relative lemma and first variations. Uses the arithmetic of ranks180.py."""
from runpy import run_path
from pathlib import Path
run_path(str(Path(__file__).resolve().with_name("limit.py")))

from functools import cache
from fractions import Fraction
from math import gcd,lcm
from flint import fmpz_mat

@cache
def mon(e,w):
    if w==0:
        return ((),)
    if e<2 or w<2:
        return ()
    return mon(e-1,w)+tuple(p+(e,) for p in mon(e,w-e))

def times(P,Q):
    return tuple(sorted(P+Q))

@cache
def power(e,q,w):
    # Y=(1+sum x_j t^j)^(q/e), from e W Y'=q W' Y.
    if w==0:
        return {():Fraction(1)}
    a={}
    for j in range(2,min(e,w)+1):
        c=Fraction(q*j-e*(w-j),e*w)
        for p,v in power(e,q,w-j).items():
            r=times(p,(j,))
            a[r]=a.get(r,0)+c*v
    return {p:v for p,v in a.items() if v}

def column(poly,p=()):
    scale=lcm(*(x.denominator for x in poly.values()))
    return {times(m,p):int(x*scale) for m,x in poly.items()}

def image(e,m,w):
    return [column(power(e,m,m+i),p)
            for i in range(1,e) for p in mon(e,w-m-i)]

def rank(cols):
    if not cols:return 0
    rows=sorted(set().union(*cols))
    index={p:j for j,p in enumerate(rows)}
    mat=fmpz_mat(len(rows),len(cols))
    for i,col in enumerate(cols):
        for p,c in col.items():
            mat[index[p],i]=c
    return mat.rank()


Q=Fraction

def add(*terms):
    out={}
    for c,poly,t in terms:
        for p,v in poly.items():
            x=times(t,p)
            out[x]=out.get(x,0)+c*v
    return {x:v for x,v in out.items() if v}

def checkgap(e,m,r):
    f=e*m-e-m
    q,u=f-m,f-r
    for i in (1,3):
        w=u+i
        g=power(e,u,w)
        if i==3:
            g=add((1,g,()),(Q(2,e*(e-1)),power(e,u,u+1),(2,)))
        cols=image(e,m,w)
        for j in (1,2):
            cols.extend(column(power(e,q,q+j),t) for t in mon(e,w-q-j))
        assert (rank(cols+[column(g)])==rank(cols))==(i==3 and r==e and e<=5)

def truncate(cols,weight):
    return [{t:v for t,v in col.items() if sum(t)<=weight} for col in cols]

def checklift(m,tuned):
    f=3*m-4
    q,s,d=2*m-4,2*m-8,m-8
    a0=f-8
    v=2+Q(2*d*(m-4),m*a0) if tuned else 0
    h=v*(Q(1,s+4)-Q(1,m+4))/(Q(1,a0)-Q(1,m+4))
    B=Q(-4*d*(d+4),m*(m+s)*a0)
    def F(i):
        return add((1,power(4,m,m+i),()),(1,power(4,s,s+i),()),(h,power(4,a0-4,a0-4+i),()))
    def V(i):
        return add((1,power(4,q,q+i),()),(v,power(4,a0,a0+i),()))
    def E(i):
        return add((1,V(i),()),(Q(1,6),V(i-2),(2,)))
    def cols(w):
        return truncate([column(g(i),t) for g,n,k in [(F,m,3),(V,q,2)] for i in range(1,k+1)
                      for j in range(w-n-i+1) for t in mon(4,j)],w)
    H=add((1,power(4,a0,a0+3),()),(Q(1,6),power(4,a0,a0+1),(2,)))
    lam=v-2-Q(2*d*(m-4),m*a0)
    base=cols(f-5)
    assert rank(base)==rank(base+truncate([column(add((1,E(3),()),(-lam,H,())))],f-5))
    assert (rank(base)==rank(base+truncate([column(E(3))],f-5)))==bool(tuned)
    if not tuned:return
    base=cols(f-4)
    assert rank(base)==rank(base+truncate([column(E(4))],f-4))
    base=cols(f-3)
    top=power(4,f-4,f-3)
    a=add((4,V(5),()),(2,V(3),(2,)),(1,V(2),(3,)),(B,top,()))
    b=add((12,E(5),()),(-2*B,top,()))
    assert rank(base)==rank(base+truncate([column(a),column(b)],f-3))

if __name__=='__main__':
    gaps=[(e,m,r) for e in range(4,7) for m in range(e+1,14) if gcd(e,m)==1 and e*m-e<=54 for r in range(e,m,e)]
    for args in gaps:checkgap(*args)
    print('Relative C1 and C3 checks',len(gaps),'upper gaps',flush=True)
    for m in (9,11,13):
        for tuned in (False,True):checklift(m,tuned)
    print('Quartic corrections m=9,11,13 passed with both coefficients')
