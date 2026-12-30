"""Finite illustrations of the weighted assignments. The general proof is algebraic."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name('limit.py')))
from fractions import Fraction as Q
from itertools import combinations,product
from math import prod,factorial
import sympy as S


def falling(w,n):
    return prod(w-h for h in range(n))


def principal(i):
    # Solve for three symmetric insertions on the 2i+1 principal slots.
    z = S.symbols('z:'+str(i+1))
    a,b = z[:-1],z[-1]
    root = prod((u-b)**2 for u in a)
    pw = {k:sum(u**k for u in a)+(i+1)*b**k for k in range(1,2*i+3)}
    def parts(n,h):
        if n==0:
            yield ()
        for k in range(1,min(n,h)+1):
            for p in parts(n-k,k):
                yield p+(k,)
    def build(G,n):
        exps = list(parts(2*i+n,2*i+1))
        cols = [S.Poly(prod(pw[k] for k in t),*z).as_dict() for t in exps]
        goal = S.Poly(G*root,*z).as_dict()
        keys = sorted(set().union(*cols,goal))
        M = S.Matrix([[v.get(k,0) for v in cols] for k in keys])
        C = S.Matrix([goal.get(k,0) for k in keys])
        x,t = M.gauss_jordan_solve(C)
        x = x.subs({p:0 for p in t})
        assert M*x==C
        terms = [(Q(r),t) for r,t in zip(x,exps) if r]
        def evaluate(vals):
            return sum(r*prod(sum(u**k for u in vals) for k in t) for r,t in terms)
        return evaluate
    return [build(1,0)]+[build(sum(u**n for u in a)+S.Rational(13,6)*b**n,n)
                          for n in (1,2)]


def test(i,j,insert):
    s=i+1
    t=s*s+s%2
    e,m=6,13
    tau=Q(m,e)
    eta=m-i-j*tau
    weights=[1]*i+[eta]+[tau]*j
    u=[2,3][:i]
    v=[0,7,11][:j+1]
    x=sum(c*h for c,h in zip(weights,u+v))/m
    nodes=[h-x for h in u+v]
    n=2*i+1+j*s
    groups=[0]*(2*i+1)+[h for h in range(1,j+1) for _ in range(s)]
    edges=[(a,b) for a,b in combinations(range(n),2) if groups[a]!=groups[b]]
    if s%2:
        edges+=list(combinations(range(2*i+1,n,s),2))
    assert len(edges)==j*(2*i+1)*s+j*(j-1)*t//2
    totals=[0]*3
    # Assign slots successively, dropping terms of zero weight or zero difference.
    def walk(L,f):
        l=len(L)
        if l==n:
            vals=[nodes[h] for h in L]
            A=vals[:2*i+1]
            z=insert[0](A)
            totals[0]+=z*f
            for h in (1,2):
                unmarked=sum(c*v**h for c,v in zip(weights,nodes))
                other=tau*sum(v**h for v in vals[2*i+1::s])
                totals[h]+=f*((unmarked-other)*z-insert[h](A))/(eta-tau)
            return
        for b,r in enumerate(weights):
            g=(r-L.count(b))*prod(nodes[L[a]]-nodes[b] for a,k in edges if k==l)
            if g:
                walk(L+[b],f*g)
    walk([],1)
    base=0
    for h,l in enumerate(v):
        other=v[:h]+v[h+1:]
        base+=prod((z-l)**2 for z in u)*prod((l-b)**(s*s)*prod((z-b)**s for z in u)
                                                for b in other)*prod((b-c)**t for b,c in combinations(other,2))
    factor=(factorial(2*i+1)//factorial(s))*factorial(j)*falling(eta,s)*falling(tau,s)**j
    assert base and totals==[factor*base*(-x)**h for h in range(3)]
    print('i',i,'j',j,'weight',len(edges)+2*i,'closed sum and powers 0,1,2 OK')


for i in (1,2):
    insert=principal(i)
    for j in (1,2):
        test(i,j,insert)
