"""Exact checks on the quartic, point evaluations and local expansions."""
from rebuild import ROOT
from real86 import POINTS,EDGES,VAL,COEFF
import sympy as sp
if not __debug__: raise RuntimeError("Enable assertions")

a,b,c,d,e=Z=sp.symbols('a b c d e')
x,y,t=sp.symbols('x y t')
def same(f,g=0):
    assert sp.expand(f-g)==0
def phi(z):
    mean=sum(z)/sp.Integer(5)
    def P(i): return sum((v-mean)**i for v in z)
    return sp.expand((30*P(4)-7*P(2)**2)/8)
def K(z):
    a,b,c,d,e=z
    return sp.expand((5*(a-b)**2+3*(a+b-2*(c+d+e)/3)**2)/4
                     -sp.Rational(2,3)*((c-d)**2+(c-e)**2+(d-e)**2))
Q=K(Z)
F=phi(Z)
G=sp.expand(Q**2-4*F)
same(G.subs(a,c),-3*(d-e)**2*(b+c-d-e)**2)
same(Q.subs({v:v+t for v in Z},simultaneous=True),Q)
same(Q.subs({v:v*x for v in Z},simultaneous=True),x*x*Q)
print("Translation, degree and cross-diagonal identity verified.")
forced13=[]
for s in POINTS:
    u=[int(i in s) for i in range(5)]
    f=sp.expand(F.subs({v:h+v*t for v,h in zip(Z,u)},simultaneous=True))
    q=sp.expand(Q.subs({v:h+v*t for v,h in zip(Z,u)},simultaneous=True))
    g=sp.expand(q*q-4*f)
    if len(s)==2:
        same(f.coeff(t,0)); same(f.coeff(t,1))
        i,j=s
        l,r,w=[v for k,v in enumerate(Z) if k not in s]
        same(f.coeff(t,2),3*(Z[i]-Z[j])**2+((l-r)**2+(r-w)**2+(w-l)**2)/2)
        same(q.coeff(t,0),3*int(s==(0,1)))
        if s!=(0,1):same(g.coeff(t,0)); same(g.coeff(t,1))
        else:same(g.coeff(t,0),9)
    else:
        same(f.coeff(t,0),1)
        same(q.coeff(t,0),2 if s[0]<2 else -1)
        if s[0]<2:same(g.coeff(t,0));same(g.coeff(t,1))
    # Here t stands for the split parameter raised to order r. Changing
    # the first component by t*x changes G by a multiple of t^2*x at
    # each possible real zero of T13 in (22). Use x of order at least 1.
    if ((len(s)==2 and s!=(0,1)) or s in ((0,),(1,))) and u[0]==u[2]:
        forced13.append(''.join(str(i+1) for i in s))
        change=sp.Poly(sp.expand(g.subs(a,a+x)-g),t,x)
        assert all(j>=2 and k>=1 for j,k in change.monoms())
print("All 15 directions verified for K_12. All 10 quadratic leading terms of phi agree.")
assert forced13==['2','13','24','25','45']
print("Five possible T13 factors in (22) and the Taylor divisibility in (23) verified.")
for counts,v in [((1,4),sp.Rational(13,20)),((2,3),sp.Rational(7,30)),
                 ((3,1,1),sp.Rational(1,2)),((2,2,1),sp.Rational(1,4))]:
    if len(counts)==2:
        i,j=counts; nodes=(j,-i)
    elif counts[0]==3:nodes=(0,1,-1)
    else:nodes=(1,-1,0)
    moments=lambda k:sum(i*j**k for i,j in zip(counts,nodes))
    assert moments(1)==0 and moments(2)>0 and moments(4)==v*moments(2)**2
print("Four stationary values of p4/p2^2 verified.")
for r in (1,2,4,7):
    f=phi([1+a*t**r,1+b*t**r,c*t**r,d*t**r,e*t**r])
    assert min(m[0] for m in sp.Poly(f,t).monoms())==2*r
print("Pair-contact substitution at orders 1,2,4,7 verified.")
same((a-c)*(d-e)-(a-d)*(c-e)+(a-e)*(c-d))
same((x*x-y*y)**2+(2*x*y)**2,(x*x+y*y)**2)
assert all(sum(h)==0 for h in COEFF)
assert len({tuple(i for i,z in enumerate(h) if not z) for h in VAL})==45
assert all(sum(not h[j] for h in VAL[:10])==4 for j in range(5,15))
m=list(map(int,'110001112222011'))
for i,j in EDGES:
    if 1 not in (i,j):assert sum(r for r,s in zip(m,POINTS) if (i in s)==(j in s))==7
for pairing in [((0,2),(3,4)), ((0,3),(2,4)), ((0,4),(2,3))]:
    for s in POINTS:
        order=sum((i in s)==(j in s) for i,j in pairing)
        assert order==(2 if s==(1,) or s in pairing else 1 if len(s)==1 or 1 in s else 0)
print("45 distinct supports, six saturated differences and three quartet products verified.")
