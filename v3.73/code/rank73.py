"""Exact decision test for GST v3.73. Run in a degree-preserving chart."""
from base71 import E,V,pol,prod,vec,Matrix,coprime,solve_constants,x
from local72 import hankel
cycles=(((1,2),(3,4),(1,5),(2,3),(4,5)),
        ((1,3),(2,4),(3,5),(1,4),(2,5)))
sigma={p:row[(j+1)%5] for row in cycles for j,p in enumerate(row)}
def edges(p):
    return [p]+[e for e in E if set(e).isdisjoint(p)]
def scaled(b,c):
    Q={}
    for i,j in E:
        Q[i,j]=c[i,j]*prod(b[e] for e in edges((i,j)))
        Q[j,i]=-Q[i,j]
    return Q
def residue(b,Q,p,e):
    if e not in edges(p): raise ValueError("invalid modulus")
    i,j=p
    k=min(set(V)-set(p)) if e==p else e[0]
    L=b[e]
    return L,(Q[j,k]*Q[i,k].invert(L)).rem(L)
def block(L,R):
    return Matrix.hstack(*(vec((f*pol(x**j)).rem(L),6)
                            for f in (-R,pol(1)) for j in range(3)))
def system(b,Q,p):
    return Matrix.vstack(*(block(*residue(b,Q,p,e)) for e in edges(p)))
def decide(data):
    if set(data)!=set(E): raise ValueError("ten keys i < j required")
    b={e:pol(data[e]) for e in E}
    if any(z.degree()!=6 for z in b.values()) or not coprime(b.values()):
        raise ValueError("pairwise coprime sextics required")
    c=solve_constants(b)
    if c is None: return "constants",None
    Q=scaled(b,c)
    if system(b,Q,(1,2)).rank()==6: return "global",None
    ranks={p:hankel(*residue(b,Q,p,sigma[p])).rank() for p in E}
    return ("completion" if all(r==2 for r in ranks.values()) else "local"),ranks
