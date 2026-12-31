"""Exact degree-30 completion test. The affine chart must keep all ten degrees six."""
import resource
soft,hard=resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS,(min(i for i in (soft,hard,27500000000) if i>=0),hard))
from itertools import combinations
from math import prod
from sympy import Poly, Matrix, QQ, symbols
x=symbols('x')
V=range(1,6)
E=list(combinations(V,2))
K=(3,4,5)
def pol(f):
    return Poly(f,x,domain=QQ)
def coprime(seq):
    return all(f.gcd(g).degree()==0 for f,g in combinations(seq,2))
def vec(p,n):
    return Matrix([p.nth(i) for i in range(n)])
def solve_constants(b):
    c={(1,i):1 for i in range(2,6)}
    c[2,3]=1
    for i,j in combinations(K,2):
        terms={(i,j):(b[1,2]*b[i,j])**2,(2,j):-(b[1,i]*b[2,j])**2,
               (2,i):(b[1,j]*b[2,i])**2}
        keys=[k for k in terms if k not in c]
        A=Matrix.hstack(*(vec(terms[k],25) for k in keys))
        y=vec(-sum((c[k]*v for k,v in terms.items() if k in c),pol(0)),25)
        try:
            sol,params=A.gauss_jordan_solve(y)
        except ValueError:
            return None
        if params.rows or any(t==0 for t in sol): return None
        c.update(zip(keys,sol))
    return c
def blocks(b,c):
    for k in K:
        p,q=[j for j in K if j!=k]
        C=prod(b[tuple(sorted((j,k)))] for j in (p,q))
        yield k,-c[2,k]*b[2,k]*b[1,p]*b[1,q],b[1,k]*b[2,p]*b[2,q],C
def matrix(b,c,full=False):
    rows=[]
    for k,A,B,C in blocks(b,c):
        L=b[1,2]*C if full or k==3 else C
        rows.append(Matrix.hstack(*(vec((f*pol(x**i)).rem(L),L.degree())
                                   for f in (A,B) for i in range(3))))
    return Matrix.vstack(*rows)
def recover(b,c,v):
    a={j:pol(sum(v[3*(j-1)+i]*x**i for i in range(3))) for j in (1,2)}
    for k,A,B,C in blocks(b,c):
        a[k]=(A*a[1]+B*a[2]).exquo(b[1,2]*C)
    return a
def complete(data):
    if set(data)!=set(E): raise ValueError("Use all ten ordered keys i < j")
    b={k:pol(v) for k,v in data.items()}
    if any(p.degree()!=6 for p in b.values()) or not coprime(b.values()):
        raise ValueError("Need pairwise coprime sextics in a chart preserving degree")
    c=solve_constants(b)
    if c is None: return "constants",None
    M=matrix(b,c)
    rank=M.rank()
    if rank!=5: return f"rank {rank}",None
    a=recover(b,c,M.nullspace()[0])
    if (any(p.is_zero or p.degree()>2 for p in a.values()) or
        sum(1 for p in a.values() if p.degree()<2)>1 or
        not coprime(list(a.values())+list(b.values()))):
        return "factors",None
    d={}
    for i,j in E:
        rest=set(V)-{i,j}
        d[i,j]=c[i,j]*b[i,j]*prod(a[k] for k in rest)*prod(b[e] for e in E if set(e)<=rest)
    f={1:pol(0),**{j:d[1,j] for j in range(2,6)}}
    if any(f[j]-f[i]!=d[i,j] for i,j in E): raise ArithmeticError("additivity")
    return "completion",(a,c,f)
