"""Additional affine algebra check of the simple boundary terms over Q."""
import limit
from itertools import product
from math import prod
from sympy import symbols, QQ, groebner
from flint import fmpq, fmpq_mat
u,v,t,w = xs = symbols("u v t w")
a = 1+u**2+t-2*u*t
A = (u**2-1)*t**2+2*u*t*(1-u)-1
b,B = [p.xreplace({u:v,t:w}) for p in (a,A)]
M = v**2+u**2*t*(2-t*w)
N = u**2+v**2*w*(2-t*w)
G = groebner([a,A,N,M*B],*xs,order="grevlex",domain=QQ)
lm = [g.LM(order=G.order).exponents for g in G.polys]
def successor(m,i):
    return tuple(x+int(j==i) for j,x in enumerate(m))
basis = [(0,0,0,0)]
for m0 in basis:
    for j in range(4):
        m = successor(m0,j)
        if m not in basis and all(any(x<y for x,y in zip(m,h)) for h in lm):
            basis.append(m)
    assert len(basis)<=70
n = len(basis)
assert n==70
I = fmpq_mat([[int(i==j) for j in range(n)] for i in range(n)])
def multiplication(i):
    M = fmpq_mat(n,n)
    for j,h in enumerate(basis):
        m = successor(h,i)
        if m in basis:
            M[basis.index(m),j]=1
            continue
        r = G.reduce(prod(x**e for x,e in zip(xs,m)))[1].as_poly(*xs)
        for key,c in r.terms():
            if c:M[basis.index(key),j] = fmpq(int(c.p),int(c.q))
    return M
U,V,T,W = mats = list(map(multiplication,range(4)))
assert all(X*Y==Y*X for X,Y in product(mats,repeat=2))
for j,h in enumerate(basis):
    col = fmpq_mat([[int(i==0)] for i in range(n)])
    for X,e in zip(mats,h):
        for _ in range(e):col=X*col
    assert all(col[i,0]==int(i==j) for i in range(n))
def pair(U,T):
    return I+U*U+T-2*U*T,(U*U-I)*T*T+2*U*T*(I-U)-I
a0,A0=pair(U,T)
b0,B0=pair(V,W)
M0=V*V+U*U*T*(2*I-T*W)
N0=U*U+V*V*W*(2*I-T*W)
assert all(Z==0*I for Z in [a0,A0,N0,M0*B0])
C=U*U+V*V-(U+V)*T*W+T+W
L=(2*I-T)*(2*U*U*C-M0)-U*U*b0
# Block triangular Jacobian of (a,A,N,M B) in (u,t,v,w).
J1=(2*U-2*T)*(2*(U*U-I)*T+2*U*(I-U))-(I-2*U)*(2*U*T*T+2*(I-2*U)*T)
J2=2*V*W*(2*I-T*W)*(M0*(2*(V*V-I)*W+2*V*(I-V))-B0*U*U*T*T)
J2-=2*V*V*(I-T*W)*(M0*(2*V*W*W+2*(I-2*V)*W)+2*V*B0)
assert (U*V*T*W*(2*I-T)).rank()==70
print('Rational algebra dimension',n,'all basis and relation checks passed.')
for name,X in [('L',L),('Jacobian',J1*J2),('product',J1*J2*L)]:
    r = [X.rank(),(X*X).rank(),(X*X*X).rank()]
    assert r=={'L':[60,56,56],'Jacobian':[64,60,60],'product':[56,56,56]}[name]
    print(name,'ranks of powers 1, 2, 3',r,flush=True)
