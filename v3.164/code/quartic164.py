"""Verify the two normal forms for the profiles with ten pair directions."""
import limit
from itertools import combinations, combinations_with_replacement
from math import prod
import sympy as s

P, D, u, v = X = s.symbols("P D u v")
Z = P-D
A = P-2*D
points = {}
for i,j in combinations("12345",2):
    a0,b0,c0,d0 = [int(k in (i,j))-int("5" in (i,j)) for k in "1234"]
    points[i+j] = (a0+b0,c0+d0,a0-b0,c0-d0)
mon = s.Matrix([prod(c) for c in combinations_with_replacement(X,4)])
gr = mon.jacobian(X).T
def at(g, p):
    return g.subs(dict(zip(X, points[p])))
def verify(pair, q, r, pl, scale, h, k):
    a,b = pair
    base = sorted(set(points) - set(pair))
    assert [at(q,p) for p in points] == [int(p == a) for p in points]
    assert [at(r,p) for p in points] == [int(p == b) for p in points]
    j = prod(pl)/scale
    for f in pl:
        assert sum(at(f,p)==0 for p in base)==4
        assert at(f,a) and at(f,b)
    for p in base:
        assert sum(at(f,p)==0 for f in pl)==2
    rank = s.Matrix.vstack(*(at(gr,p) for p in base)).rank()
    assert rank == 31
    pol = [s.Poly(expr,*X) for expr in (q*q,q*r,r*r,j)]
    assert s.Matrix([[g.coeff_monomial(c) for c in mon] for g in pol]).rank()==4
    assert at(j,a)==at(j,b)==1
    for p,x,y in ((a,q,r),(b,r,q)):
        assert all(at(s.diff(j-h*x-k*y,z),p)==0 for z in X)
    print(a,b,"quartic dimension",len(mon)-rank,"linear coefficients",h,k)
    return j

q=(3*P**2-4*P*D+5*u**2-4*v**2)/12
r=(3*D**2-4*P*D+5*v**2-4*u**2)/12
# q,r have value one at the two characteristic vectors.
V=verify(("12","34"),q,r,[Z+i*u+j*v for i in (-1,1) for j in (-1,1)],16,2,1)
W=verify(("12","34"),q,r,[2*P-D-v,2*P-D+v,A-u,A+u],64,2,s.Rational(7,4))
assert s.expand(4*W-2*V-(q+2*r)*(2*q+r))==0
# The normalizations q,r are one fourth of Q/3,R/3.  Divide T by four too.
def disc(V,q,r):
    return (7*V-(q-r)**2)**2-36*V*(q+r)**2
a,b,c,d,t,M=s.symbols("a b c d t M")
for i,pt in enumerate(("12","34")):
    g=disc(V,q,r)
    assert at(g,pt)==0
    assert all(at(s.diff(g,z),pt)==0 for z in X)
    dx=s.Matrix([a,b,c,d])
    hess=at(s.hessian(g,X),pt)
    assert s.expand((dx.T*hess*dx)[0]/2+3*((4*c**2+d**2) if i==0 else (c**2+4*d**2))*4)==0
U=1+b*t
R=c*t+t**2
L=1+(2*b+c)*t+M*t**2+(b+2*c)*t**3+t**4
g=s.Poly(disc(L,U,R),t)
assert g.degree()==6 and g.nth(0)==g.nth(1)==0
for power, x,y in ((2,b,c),(6,c,b)):
    assert s.expand(g.nth(power)-48*(M-x**2-x*y-s.Rational(13,16)*y**2-1))==0
print("disjoint identity and endpoint inequalities verified")
q=(2*P*D+2*u**2-4*v**2+6*u*Z)/12
r=(2*P*D+2*u**2-4*v**2-6*u*Z)/12
J=verify(("15","25"),q,r,[u-v,u+v,A-u,A+u],8,2,-s.Rational(1,2))
assert s.expand(q-r-u*Z)==0
assert s.expand((9*(q+r)**2-64*J-((A**2-u**2)-2*(u**2-v**2))**2).subs(P,D))==0
L=1+(2*b-c/2)*t+M*t**2+(2*c-b/2)*t**3+t**4
assert s.expand(L/t**2-t**2*L.subs(t,-1/t)-3*(b+c)*(t+1/t)/2)==0
print("adjacent identities verified")

def centered(f):
    return f-(P+D)/5
Y = [centered(f) for f in [(P+u)/2,(P-u)/2,(D+v)/2,(D-v)/2,0]]
K = (7*sum(f**2 for f in Y)**2-30*sum(f**4 for f in Y))/24
assert s.expand(2*K-J+q**2+r**2-q*r/2)==0
q=(3*P**2-4*P*D+5*u**2-4*v**2)/12
r=(3*D**2-4*P*D+5*v**2-4*u**2)/12
assert s.expand(K-V+q**2+r**2+q*r)==0
assert s.expand((9*V-(q-r)**2).subs(P,D))==0
for p in points:
    assert all(at(s.diff(K,z),p)==0 for z in X)
    assert at(s.hessian(K,X),p).rank()==3
assert at(s.hessian(K,X),'12').eigenvals()=={0:1,-s.Rational(1,6):1,-2:1,-s.Rational(1,2):1}
assert at(s.hessian(K,X),'15').eigenvals()=={0:1,-s.Rational(1,2):2,-1:1}
assert s.Matrix.vstack(*(at(gr,p) for p in points)).rank()==34
print("unique common quartic and transverse Hessians verified")
assert 6*at(s.hessian(K,X),'12')==s.diag(0,-1,-12,-3)
assert 6*at(s.hessian(K,X),'15')==s.Matrix([[-4,1,-2,0],[1,-1,-1,0],[-2,-1,-4,0],[0,0,0,-3]])
for k in (1,2):
    assert s.Rational(k*(5-k)**4+(5-k)*k**4, (k*(5-k)**2+(5-k)*k**2)**2)==[s.Rational(13,20),s.Rational(7,30)][k-1]
def leading(g):
    return s.Poly(g,t).nth(2)
assert s.expand(leading(U**2+U*R+R**2)-(b**2+b*c+c**2+1))==0
assert s.expand(leading(U**2-U*R/2+R**2)-(b**2-b*c/2+c**2-s.Rational(1,2)))==0
for p in ("12","34"):
    assert at(Z,p)!=0
for p in ("15","25"):
    assert at(Z,p)>0
assert sum(at(Z,p)==0 for p in points)==4
assert sum(at(u,p)==0 for p in points)==4
print("full Hessians, normalizations and plane counts verified")

pair_labels = list(combinations(range(5),2))
def direction(pair):
    return [int(i in pair)-int(4 in pair) for i in range(4)]
def q_at(pair,target):
    v=direction(target)+[0]
    return sum((v[i]-v[j])**2*(1-3*int(i not in pair and j not in pair))
               for i,j in pair_labels)
assert all(q_at(a,b)==6*(a==b) for a in pair_labels for b in pair_labels)
for n in (1,2):
    for split in combinations(range(5),n):
        assert sum((i in split)==(j in split) for i,j in pair_labels)==(6 if n==1 else 4)
a=s.symbols("a:5")
n=3*sum(a)
w={(i,j):n/3-a[i]-a[j] for i,j in pair_labels}
assert s.expand(sum(w.values())-2*n)==0
for i,j in pair_labels:
    assert s.expand(sum(a[k] for k in range(5) if k not in (i,j))+
                    sum(w[b] for b in pair_labels if (i in b)==(j in b))-n)==0
M=s.Matrix([[int((i in pair)==(j in pair)) for pair in pair_labels] for i,j in pair_labels])
assert M.det()!=0
print("Pair dual basis, incidence weights, equality formulas. Determinant",M.det())
vectors = [direction(pair) for pair in pair_labels]
for k,rank in [(3,3),(5,4)]:
    assert all(s.Matrix(t0).rank()==rank for t0 in combinations(vectors,k))
assert [p for p,(v1,v2,v3,v4) in zip(points,vectors) if v1+v2==v3+v4]==["13","14","23","24"]
x,y,r0,s0 = s.symbols("x y r0 s0")
te = r0**2+s0**2
ue,we = [r0**2-s0**2+sign*2*r0*s0 for sign in (1,-1)]
assert s.expand(ue**2+we**2-2*te**2)==0
to = y*s0**2-x*r0**2
uo,wo = to+2*x*r0*(r0-s0),to+2*y*s0*(r0-s0)
common = 4*r0*s0*(r0-s0)*(y*s0-x*r0)
for value,scale in [(uo,x),(wo,y)]:
    assert s.expand(value**2-to**2-common*scale)==0
for n in range(2,21):
    m=n//2
    if n%2:
        vals = [e.subs({r0:x**m,s0:2*y**m}) for e in (to,uo,wo)]
    else:
        vals = [e.subs({r0:x**m,s0:y**m}) for e in (te,ue,we)]
    T,U,W = vals
    assert s.gcd(s.gcd(T,U),W)==1
    assert s.Matrix([[s.expand(e).coeff(x,i).coeff(y,n-i) for i in range(n+1)]
                      for e in vals]).rank()==3
    fs = [T+U,T-U,T+W,T-W,0]
    total = 0
    for pair in pair_labels:
        g = 0
        for i,j in pair_labels:
            if (i in pair)==(j in pair):
                g=s.gcd(g,fs[i]-fs[j])
        total += s.Poly(g,x,y).total_degree()
    assert total==2*n-n%2
print("Rank three: two identities and all ten pair gcds in degrees 2 through 20.")
from collections import Counter
from math import gcd

def five_normal(L):
    L = [int(a) for a in L]
    L.append(-sum(L))
    return tuple((1 if next(t for t in L if t)>0 else -1)*u//gcd(*L) for u in L)
def type5(L):
    return min(tuple(sorted(L)),tuple(sorted(-t for t in L)))
marks = [(i,) for i in range(5)]+pair_labels
planes = set()
for triple in combinations(marks,3):
    normal=s.Matrix([direction(v) for v in triple]).nullspace()
    if len(normal)==1:
        L=normal[0]
        planes.add(five_normal(L*s.ilcm(*(v.q for v in L))))
counts=Counter((type5(n),sum(sum(n[i] for i in m)==0 for m in marks)) for n in planes)
assert counts=={((-1,0,0,0,1),7):10,((-2,-1,1,1,1),3):20,((-1,-1,0,1,1),5):15}
print("All 455 triples, 45 planes and the three normal types verified.")
P,Q,R,S=s.symbols("P Q R S")
E=Q*R-P*S
T=P*S**2-Q*R**2
U,W=T+2*R*E,T+2*S*E
for value,tgt in [(U,P),(W,Q)]:
    assert s.expand(value**2-T**2-4*R*S*E*(S-R)*tgt)==0
assert s.expand(U-P*(R-S)**2-(Q-P)*R**2)==0
assert s.expand(U-Q*(R-S)**2-(Q-P)*S*(2*R-S))==0
assert s.expand(U-W-2*(R-S)*E)==s.expand(U+W-2*(Q-P)*R*S)==0
for m in range(1,11):
    vals = {P:y**2,Q:y**2+(x-y)**2,R:x**m,S:y**m}
    t0,u0,w0=[s.Poly(g.subs(vals),x,y,domain=s.QQ) for g in (T,U,W)]
    j=t0.gcd(u0).gcd(w0)
    assert j.as_expr()==x-y
    t,u,w=[g.exquo(j) for g in (t0,u0,w0)]
    assert s.Matrix([[g.coeff_monomial(x**i*y**(2*m+1-i)) for i in range(2*m+2)]
                      for g in (t,u,w)]).rank()==3
    assert u.gcd(w).as_expr()==x-y
    assert (u**2-t**2).gcd(w**2-t**2).total_degree()==4*m
print("Odd parametrization and singleton examples in odd degrees 3 through 21 verified.")
