"""Exclude proportional endpoint pairs when h is constant at length three."""
import limit
import sympy as sp
from flint import fmpz_mpoly_ctx

R=fmpz_mpoly_ctx.get(('d','c','t'))
d,c,t=R.gens()
# d first holds the half-difference of u and v. After compression d means uv.
u,v=c+d,c-d
U,V=u*u,v*v
K=1+U+(1-2*u)*t
L=1+V+(1-2*v)*t
A=(U-1)*t*t+2*u*(1-u)*t-1
B=(V-1)*t*t+2*v*(1-v)*t-1
M=V+U*t*(2-t*t)
N=U+V*t*(2-t*t)
D=(2-t)*(K+L)
h=A*L**2+B*K**2+2*K*L*(U+V-(u+v)*t*t+2*t)
T=A*N*L-B*M*K
P=K*L*(U*L-V*K)+D*(U*L*A+K*M)
Q=K*L*(V*K-U*L)+D*(V*K*B+L*N)
H=U*L*A+K*M+V*K*B+L*N
assert P+Q==D*H
def convert(f):
    assert all(a%2==0 for a,b,e in f.monoms())
    g=R.from_dict({(a//2,b,e):m for (a,b,e),m in f.to_dict().items()})
    return g.compose(c*c-d,c,t)

def exact(f,g):
    q,r=divmod(f,g)
    assert r==0 and q
    return q
def primitive(f):
    return exact(f,f.content())

F=list(map(primitive, map(convert, [h, exact(T,d*(t-1)),exact(P-Q,d),exact(H,t)])))
assert [f.degrees() for f in F]==[(3,4,4),(2,3,5),(3,5,6),(3,4,3)]
units=(c*(c-t)**2*(t-1)**5, c*(c-t)*(t-1), (c-t)**2)
pairs=[(2,3),(1,3),(0,1)]
E=[primitive(exact(F[i].resultant(F[j],0),unit)) for (i,j),unit in zip(pairs,units)]
assert [e.degrees() for e in E]==[(0,9,15),(0,9,19),(0,9,21)]
r1,r2=[E[0].resultant(e,1) for e in E[1:]]
assert (r1.total_degree(),r2.total_degree())==(291,306)
g=primitive(r1.gcd(r2))
assert g==t**4*(t-1)**6*(3*t*t-3*t+1)**3*(t*t-t-1)**12*(t+1)**23
print("Proportional pairs: degrees 291 306, primitive gcd degree 63.")

gens=sp.symbols('d c t')
def lift(f):
    return sp.Poly.from_dict({k:int(v) for k,v in f.to_dict().items()},gens,domain=sp.QQ).as_expr()
for f,size,e in [(3*t*t-3*t+1,6,1),(t*t-t-1,6,1),(t+1,4,2)]:
    G=sp.groebner(list(map(lift,F+[f])),*gens,domain=sp.QQ,order='grevlex')
    assert len(G.polys)==size and G.reduce(lift(convert(K*L)**e))[1]==0
    print("Exceptional factor",f,"basis size",size,"zero-remainder exponent",e)
