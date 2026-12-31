"""Exact tests. Run with Python 3.10+ and SymPy on Linux/WSL."""
import resource
soft,hard=resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS,(min(n for n in (soft,hard,27_500_000_000) if n>=0),hard))
if not __debug__:raise SystemExit("Run without -O")
from itertools import combinations as choose
from math import gcd,prod
import sympy as s
V=s.symbols('a b c d')
M=[((1,2),(3,4)),((1,3),(2,4)),((1,4),(2,3))]
def forms(v):
    a,b,c,d=v
    L=[(a-b)*(c-d),(a-c)*(d-b),(a-d)*(b-c)]
    def f(x,y):return x*x-x*y+y*y
    Z=[f(a,b)-f(c,d),f(a,c)-f(b,d),f(a,d)-f(b,c)]
    F=sum(x**4-x**3*(sum(v)-x)+x*x*sum(v[i]*v[j] for i,j in choose(range(4),2) if k not in (i,j)) for k,x in enumerate(v))-3*prod(v)
    S=[F-L[i-2]*L[i-1]-Z[i]**2 for i in range(3)]
    return L,Z,F,S
L,Z,F,S=forms(V)
def zero(x):assert s.expand(x)==0
w=[x-sum(V)/5 for x in (0,*V)]
zero(8*F-30*sum(x**4 for x in w)+7*sum(x*x for x in w)**2)
zero(sum(L))
zero(sum(x*y for x,y in zip(L,S))-6*prod(L))
zero(sum(x*y*y for x,y in zip(L,S))+4*F*prod(L))
print('Centered quartic and three polynomial identities: PASS')
nodes=range(5)
edges=list(choose(nodes,2))
parts=[(i,) for i in nodes]+edges
def van(g,v,order):
    if order:zero(g.subs(v))
    if order==2:
        for x in V:zero(g.diff(x).subs(v))
for e in parts:
    v=dict(zip(V,[int(i in e)-int(0 in e) for i in range(1,5)]))
    van(F,v,2*int(len(e)==2))
    for i,m in enumerate(M):
        van(L[i],v,sum(len(set(e)&set(k))!=1 for k in m))
        van(S[i],v, int(e!=(0,)) if len(e)==1 else 2-int(e in m))
print('15 split directions, seven forms and required first derivatives: PASS')
p,q,r,N,u,h=s.symbols('p q r N u h')
zero(N+6*h*u+9*u*u-8*(3*h*u-N)-9*(u*u-2*h*u+N))
zero(s.resultant(u*u-2*h*u+N,3*h*u-N,u)-N*(N+3*h*h))
I=s.I
T=s.sqrt(3)*p+I*q+r
sub={p:-(10*I*q+r)/s.sqrt(3)}
zero((T+9*I*q).subs(sub))
zero(3*(p*p+q*q+r*r).subs(sub)-(-97*q*q+20*I*q*r+4*r*r))
zero((T*T+6*r*T+27*r*r).subs(sub)-(-81*q*q-54*I*q*r+27*r*r))
assert -97*27!=(-81)*4
print('Tangency resultant and exceptional secant: PASS')
def powers(n):
    p=2
    while p*p<=n:
        m=1
        while n%p==0:n//=p;m*=p
        if m>1:yield m
        p+=1
    if n>1:yield n
count=points=0
for span in range(4,26):
    for t in choose(range(1,span),3):
        if gcd(*t,span)!=1:continue
        values=(0,*t,span)
        G=gcd(*((y-x)*(z-x)*(z-y) for x,y,z in choose(values,3)))
        powersG=list(powers(G))
        count+=1
        for base in range(5):
            U=(values[base],)+values[:base]+values[base+1:]
            R=dict.fromkeys(parts,1)
            for m in powersG:
                cls={x%m for x in U}
                assert len(cls)==2
                e=min((tuple(i for i in nodes if U[i]%m==a) for a in cls),key=len)
                R[e]*=m
            D=prod(R[i,] for i in range(1,5))
            A=R[0,]**2*D
            C=prod(R[0,i] for i in range(1,5))
            P=[R[e]*R[f] for e,f in M]
            B=C*prod(P)
            L,Z,F,S=forms([x-U[0] for x in U[1:]])
            assert D*R[0,]*B==G and F>0 and F%(B*B)==0
            assert L[0]>0>L[1] and L[2]>0
            for i in range(3):
                j,k=i-2,i-1
                assert L[i]%(A*C*P[i]**2)==0
                assert S[i]%(D*C*C*P[i]*P[j]**2*P[k]**2)==0
                assert L[j]*L[k]+S[i]-F==-Z[i]**2
            points+=1
print('Primitive sets through span 25:',count)
print('Distinguished-node choices:',points)
print('Divisibility checks:',7*points)
print('All checks passed.')
