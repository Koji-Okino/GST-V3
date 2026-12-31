"""Check the proportional substitution straight from the two endpoint quotients."""
import limit
import sympy as sp
import cubics122 as raw
from prop127 import R,u,v,t,K,L,A,B,M,N,h,T,D,P,Q,H,c,d,convert,F,E,g
from flint import fmpz_mpoly_ctx

def evaluate(expr):
    gens=(raw.u,raw.v,raw.x,raw.p,raw.y,raw.q)
    vals=(u,v,L,L*t,K,K*t)
    total=R.constant(0)
    for powers,coeff in sp.Poly(expr,*gens,domain=sp.ZZ).terms():
        term=R.constant(int(coeff))
        for power,val in zip(powers,vals):
            term*=val**power
        total+=term
    return total

def coeff(expr,i):
    return evaluate(sp.expand(expr).coeff(raw.r,i))

assert not evaluate(raw.relation)
assert evaluate((1+raw.u**2)*raw.x+(1-2*raw.u)*raw.p)==K*L
assert evaluate(raw.ell)==K*L-D
assert K-L==4*d*(c-t)
A0,A1,B0,B1=[coeff(f,i) for f in (raw.a,raw.b) for i in (0,1)]
assert (A0,A1,B0,B1)==(L*L*A,L*L*K*M,K*K*B,L*K*K*N)
assert coeff(raw.h,1)==h
assert A0*B1-B0*A1==K*K*L*L*T
m,n=u*u*L,v*v*K
c0,c1,e0,e1=[coeff(f,i) for f in (raw.c,raw.d+raw.b) for i in (0,1)]
assert (c0,c1,e0,e1)==(L*L,-n*L*L,-K*K,m*K*K)
assert K*L*(c1+m*c0)+D*(A1+m*A0)==L*L*P
assert -K*L*(e1+n*e0)+D*(B1+n*B0)==K*K*Q
assert P+Q==D*H
assert all(convert(f).compose(c*c-d*d,c,t)==f for f in [K*L,h,T//(d*(t-1)),(P-Q)//d,H//t])
print("Endpoint relation and K-L, slopes and constants, h, T, P, Q, D H, and compression verified.")
# Repeat all five eliminations using SymPy Sylvester determinants/subresultants.
def to_sp(poly):
    return sp.Poly.from_dict({m:int(v) for m,v in poly.to_dict().items()},sp.symbols('d c t'),domain=sp.ZZ)
p0,p1,p2,p3=map(to_sp,F)
D1,C1,T1=p0.gens
def canonical(poly):
    return poly.primitive()[1]*sp.sign(poly.LC())
for aa,bb,f,div in [(p2,p3,E[0],C1*(C1-T1)**2*(T1-1)**5),
                     (p1,p3,E[1],C1*(C1-T1)*(T1-1)),
                     (p0,p1,E[2],(C1-T1)**2)]:
    r=aa.resultant(bb).exquo(sp.Poly(div,C1,T1,domain=sp.ZZ))
    assert canonical(r)==canonical(sp.Poly(to_sp(f).as_expr(),C1,T1,domain=sp.ZZ))
q0,q1,q2=[sp.Poly(to_sp(f).as_expr(),C1,T1,domain=sp.ZZ) for f in E]
z1,z2=(q0.resultant(f) for f in [q1,q2])
assert (z1.degree(),z2.degree())==(291,306)
assert canonical(z1.gcd(z2))==sp.Poly(to_sp(g).as_expr(),T1,domain=sp.ZZ)
print("Five resultant checks in SymPy and the primitive gcd agree.")
