"""Exact checks for profile 110002222223011, using SymPy only."""
from itertools import combinations
from pathlib import Path
import sympy as sp
if not __debug__: raise RuntimeError("Enable assertions")
profile="110002222223011"
orders="AGJBnHjOgLh AGlHnBLOgLh AGlHnKgObkh AGlHnlbOgLh AHKBoGkNhLg AHlGoBLNhLg AHlGoJhNbjg AHlGolbNhLg".split()
data = Path(__file__).resolve().parents[1] / "data" / "survivors.txt"
assert orders == [w for p,w in map(str.split, data.read_text(encoding="ascii").splitlines()) if p==profile]
edges=[''.join(z) for z in combinations("12345",2)]
names=list("12345")+edges
weights=dict(zip(names,map(int,profile)))
def visible(e,A):return len(set(e)&set(A))==1
def forced(e):return [A for A in names if weights[A] and not visible(e,A)]
assert ''.join(str(9-sum(weights[A] for A in forced(e))) for e in edges)=='5002111000'
cross="13 14 23 24 35 45".split()
for e,f,v in [('13','14',['2','25']),('23','24',['1','15']),('35','45',['1','2','12'])]:
    assert sorted(forced(e)+forced(f)) == sorted(cross+v*2)
assert sum(weights[e] for e in cross)==10
def sign(e,w):
    b=1
    for c in w:
        A=names[ord(c.upper())-65]
        if visible(e,A):
            return b*(1 if e[0] in A else -1)*(-1 if c.islower() else 1)
        b=-b
    raise ValueError
for w in orders:
    assert not set("FI")&set(w.upper())
    assert [sign(e,w)for e in ("13","14","35","45")]==[1,1,*([-1,1] if w[1]=="G" else [1,-1])]
print('Order signs and split multiplicities verified')
def zero(z):assert sp.cancel(z)==0,z
u,v,t,w,x,y,a,b,c,W,Z,Q,V,L,A,B,P,H,S,l,d,r=sp.symbols("u v t w x y a b c W Z Q V L A B P H S l d r")
def K(J,i,j):
    G=[k for k in range(5) if k not in (i,j)]
    return (5*(J[i]-J[j])**2/4+3*(J[i]+J[j]-2*sum(J[k]for k in G)/3)**2/4
          -2*sum((J[m]-J[n])**2 for m,n in combinations(G,2))/3)
f=[u,v,t,-t,w]
k,m=K(f,2,3),K(f,0,1)+2*K(f,2,3)
zero(k-(5*t*t-u*u-v*v-w*w+2*(u*v+u*w+v*w)))
zero(m-3*(2*t*t+u*v+u*w+v*w-w*w))
for e,j in weights.items():
    if not j:continue
    J=[sp.Integer(i in e)for i in "12345"]
    zero(K(J,2,3)-(-1 if len(e)==1 else 0))
    zero(K(J,0,1)+2*K(J,2,3)-(3 if e=='12' else 0))
    if e in ("2","13","14","35","45"):zero(J[0]+J[4]-J[2]-J[3])
    if e in ("1","23","24","35","45"):zero(J[1]+J[4]-J[2]-J[3])
zero(k-(2*m/3+w*w-u*u-v*v+t*t))
zero((u+w)*(v+w)-m/3-2*(w*w-t*t))
zero((-l*x*x*y*y*c*c+2*(B*W+c*S)*B*W-(B*W+c*S)**2-B*B*(W*W-d*c))
     -c*(d*B*B-c*(S*S+l*x*x*y*y)))
zero(a*x*(d*x*y-W*L)-c*(S*L+y*H)-y*(d*x*x*a-c*H)+L*(x*a*W+c*S))
s,h,z=sp.symbols('s h z')
l=s-1;T=s*x+(1-s)*y;S0=-(s-1)*(s*(x-y)**2+x*y)
a=s*s*x*x+2*s*(1-s)*x*y+s*(s-1)*y*y
zero(a-T*T-l*y*y)
zero(S0-x*T+a)
zero(y*S0*S0+a*(x+y)*S0+(s-1)/s*x*a*a+l*x*x*y**3)
print("Quadrics and normalization identities verified")
g=2*h*(2*s-1)/(s*(h+1))
F=s*s*(s-1)*(h+1)**2*(h-1)**2-(2*s-1)**2*(s-1)*h*(h-1)**2-9*h*(h+1)**2
zero((g*g-4*h)*(h-1)**2*s*s*(s-1)+36*h*h+4*h*F/(h+1)**2)
P=1+(g-z)/h-3*(s-1)/(2*s)+(2*z-g)*(h-1)*(s-1)*(s*z+1-s)/(12*h)
P=sp.factor(P.expand().subs(z**2,g*z-h))
alpha=sp.factor(P.subs(z,0));beta=sp.factor(P.diff(z))
U=-beta;V=sp.factor(alpha+beta*g);D=sp.factor(alpha*alpha+alpha*beta*g+beta*beta*h)
J=sp.factor((U+V-D)**2-4*U*V/s)
u,v,d=sp.symbols("u v d")
r=(s-1)/s
W=d*(u*x+v*y);c=(W*(x+y)-d*x*y)/r
zero(sp.discriminant(W**2-d*c,x)-d**4*y**2*((u+v-1)**2-4*u*v/s)/r**2)
Vn=sp.cancel(6*s*(h+1)**2*V)
Jn=sp.cancel(1296*h*h*s**4*(h+1)**6*J)
R=sum(t*(s-1)**i for i,t in enumerate([6561,28107,50220,49518,32274,14508,3933,439,16]))
zero(sp.resultant(F,Vn,h)+2592*s**7*(s-1)**3*(2*s-1)**4)
zero(sp.resultant(F,Jn,h)+180551034077184*s**22*(s-1)**9*(2*s-1)**12*R)
X=sp.symbols("X")
for a,b,G in [(sp.Rational(19,100),sp.Rational(21,100),Jn),(5,6,Vn)]:
    assert F.subs({h:a,s:2})*F.subs({h:b,s:2})<0
    Q=G.subs(s,2)
    test=sp.Poly(sp.cancel(Q.subs(h,(a+b*X)/(1+X))*(1+X)**sp.degree(Q,h)),X)
    assert all(c<0 for c in test.all_coeffs())
print("Both resultants, the positive shifted factor and both branch signs verified")
