"""Exact identities in the rational double cover for the two ten-pair profiles."""
import limit
from itertools import combinations, product
from math import prod
import sympy as s

F=list(s.symbols("F1 F2 F3 H")) + [s.Integer(0)]
H=F[3]
I=range(3)
cyc=[(i,(i+1)%3,(i+2)%3) for i in I]
Y=[v-sum(F)/5 for v in F]
K=(7*sum(y*y for y in Y)**2-30*sum(y**4 for y in Y))/24
P=[F[j]+F[k]-H for i,j,k in cyc]
U=[v*(v-H) for v in F[:3]]
Q=5*H**2-8*sum(v*v for v in P)+3*sum(P)**2
def quad(v):
    return 2*sum(x*x for x in v)-sum(v)**2
assert s.expand(quad(U)+4*K+Q**2/48)==0
for i,j,k in cyc:
    assert s.expand(P[j]*P[k]-U[i]-sum(U)/2-Q/8)==0
pairs=list(combinations(range(1,6),2))
def at(poly, pair):
    return poly.subs({v:int(i in pair)-int(5 in pair) for i,v in enumerate(F[:4],1)})
for pair in pairs:
    assert at(Q,pair)==(12 if pair==(4,5) else 0)
    assert at(K,pair)==0
    if pair==(4,5):
        assert all(at(v,pair)==1 for v in U)
    for i,j,k in cyc:
        if pair==tuple(sorted((j+1,k+1))):
            assert at(F[i],pair)==at(H,pair)==0
            assert at(U[j]-U[k],pair)==0
        if pair[1] in (4,5) and pair[0]<4:
            assert at(U[i],pair)==0
print("quartic identity and all ten indicators verified")
# A tuple records the old labels in new order. Labels 4,5 form the chosen odd pair.
for profile, order, x, y, z, ds, row, ll, mm in [
  ("000001222222122",(1,2,5,3,4),[2,2,1],[2,2,2],[2,2,2],6,[2,2,4],[1,1,2],[1,1,2]),
  ("000002221221222",(2,3,4,5,1),[2,2,2],[1,2,2],[2,2,2],7,[3,3,3],[1,2,2],[2,1,1])]:
    deg=dict(zip(pairs,map(int,profile[5:])))
    def wt(i,j):
        return deg[tuple(sorted((order[i],order[j])))]
    assert wt(3,4)==1
    assert [wt(j,k) for i,j,k in cyc]==x
    assert [wt(i,3) for i in I]==y and [wt(i,4) for i in I]==z
    assert 18-sum(y)-sum(z)==ds==sum(x)+1
    for i,j,k in cyc:
        assert 9-x[i]-z[i]-y[j]-y[k]==ll[i]
        assert 9-x[i]-y[i]-z[j]-z[k]==mm[i]
        assert ds-2*x[i]==row[i]==ll[i]+mm[i]
        assert row[j]+row[k]==2*(1+x[i])
        assert 2*(ds-x[i]-x[j])==row[i]+row[j]
    print(profile,"old labels",order,"S degree",ds,"pullback row degrees",row)
t,h,r,z,w=s.symbols("t h r z w")
pull={r:(t*t+h*h)/2,z:(t*t-h*h)/2,w:t*h}
assert s.expand((r**2-z**2-w**2).subs(pull))==0
assert s.expand((r+z).subs(pull)-t*t)==s.expand((r-z).subs(pull)-h*h)==0
S=s.symbols("S1:4")
X=s.Matrix(s.symbols("X1:4"))
B=s.zeros(3)
for i,j,k in cyc:
    B[i,i]=S[i]/X[i]**2
    B[i,j]=(S[k]-S[i]-S[j]+w*prod(X))/(2*X[i]*X[j])
    B[j,i]=B[i,j].subs(w,-w)
assert all(s.cancel(v)==0 for v in list(B*X)+list(B.T*X))
for a,b in product(combinations(I,2),repeat=2):
    g=s.cancel(B.extract(a,b).det()).as_numer_denom()[0]
    assert s.cancel(g.subs(w**2,quad(S)/prod(X)**2))==0
for i,j,k in cyc:
    assert s.cancel(B[j,k]-B[k,j]-w*X[i])==0
print("rational cover, all nine minors, kernel and orientation verified")
a=s.Matrix(s.symbols("a1:4"))
b=s.Matrix(s.symbols("b1:4"))
for f,norm in [(a+t*h*b, [a[i]**2-(r*r-z*z)*b[i]**2 for i in I]),
               (t*a+h*b, [(r+z)*a[i]**2-(r-z)*b[i]**2 for i in I])]:
    g=f.subs(h,-h)
    assert all(s.expand(y)==0 for y in f.cross(g)+2*t*h*a.cross(b))
    assert all(s.expand(f[i]*g[i]-norm[i].subs(pull))==0 for i in I)
    assert all(n.subs({r:0,z:1})==a[i]**2+b[i]**2 for i,n in enumerate(norm))
root=s.sqrt(3)
assert s.simplify(root*4/12-1/root)==0
rot=s.Matrix([[-1,root],[-root,-1]])/2
assert rot.T*rot==s.eye(2) and (s.eye(2)+rot+rot**2)==s.zeros(2)
v=s.Matrix([a[0],b[0]])
assert s.simplify(-2*s.Matrix.hstack(v,rot*v).det()/root-v.dot(v))==0
assert s.simplify((v-rot*v).dot(v-rot*v)-3*v.dot(v))==0
print("both base norms, cross products and clockwise equilateral angle verified")
A,B,C=s.symbols("A B C")
g=(A*r+B*z)**2-C**2*(r**2-z**2)-(z+A*B*r)**2-(A**2-1)*C**2*r**2
assert s.factor(g)==s.factor((B**2+C**2-1)*(z**2-A**2*r**2))
for sign in (-1,1):
    for direction in (-1,1):
        # Equality in the |k| estimate.
        d=direction*root/2
        half=direction*s.Rational(1,2)
        assert s.Matrix([half,-d])==rot*s.Matrix([half,d])
        k=s.cancel((sign*(-d)-sign*d)/(half*(-d)-half*d))
        assert abs(k)==2
        assert s.expand((sign*r+half*z)**2-d**2*(r**2-z**2)-(z+sign*half*r)**2)==0
        assert abs(sign*half)<abs(k)
print("disjoint residual norm and all four equality cases verified")
