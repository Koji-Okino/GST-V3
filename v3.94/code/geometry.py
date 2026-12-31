"""The path, in the x chart. Integer polynomial arithmetic throughout."""
import limit
from sympy.polys.rings import ring
from sympy import ZZ
if not __debug__:
    raise RuntimeError("Enable assertions")
R,u,z,v,x=ring('u,z,v,x',ZZ)
U=1+u
V=1+v
h=z*z-1
dv=(2*z-1)*V-z
du=(2*z-1)*U-z
pu=(z+1)*u-(z-1)**2
pv=(z+1)*v-(z-1)**2
r=2*dv
s=2*du
K=1+z*z*x
N=1+x
T=K*N
a=V*(z-1)*pu
b=U*(z-1)*pv
# X,H,M have been multiplied by r. Y,I,L have been multiplied by s.
X=a*x+r*z*z*u*x*x
Y=s*v+b*x
H=r*T+X
I=s*T+Y
C=(z*z+3)*dv+(2*V-1)*(z-1)*pu
B=b+(2+2*z*z+h*V)*du
M=r+C*x+r*z*U*x*x
L=s*V+B*x+s*z**3*x*x
W=H*I+X*Y

def coeff(p,j):
    return R.from_dict({(i,k,m,0):c for (i,k,m,n),c in p.items() if n==j})

e=coeff(W-M*L,2)
assert e.degree(u)==2
assert W-M*L==e*x*x
S=(W-r*s*T**2).exquo(R(2))
D0=K*I*M-N*H*L
D=D0.exquo((z-1)*x)
F=(M*M-r*N*N*(2*H-r*T)).exquo(x)
G=L*L-s*K*K*(2*I-s*T)
J=r*u*S-(s*z*z).exquo(R(2))*x*F
contact=D0*M-2*N*X*S
assert [p.degree(x) for p in (S,D,F,G,J)]==[4,3,3,3,3]
assert coeff(S,4)==2*z**4*u*dv*du

def det(P,Q,T0,cols):
    i,j,k=cols
    a,b,c=[coeff(P,l) for l in cols]
    d,g,f=[coeff(Q,l) for l in cols]
    m,n,o=[coeff(T0,l) for l in cols]
    return a*(g*o-f*n)-b*(d*o-f*m)+c*(d*n-g*m)

def necessary():
    first=det(D,F,G,[0,1,3]).exquo(8*u*v*du*z**2)
    second=det(D,F,G,[0,2,3]).exquo(8*u*v*dv*z**3)
    third=det(D,G,J,[0,1,3]).exquo(8*u*v*dv*du**2*z**2)
    return [first,second,third]

def project():
    small,*_=ring('u,z,v',ZZ)
    factors=[z**2*dv**3*(z-1)**9*pv**2,z**2*dv**2*(z-1)**11*pv**3,
             z**2*dv**2*(z-1)**8*pv**2]
    out=[]
    for i,(m,factor) in enumerate(zip(necessary(),factors),1):
        assert m.degrees()==[(4,14,5,0),(5,14,4,0),(4,13,5,0)][i-1]
        q=e.set_ring(small).resultant(m.set_ring(small)).set_ring(R).exquo(factor).primitive()[1]
        if q.LC<0:q=-q
        assert q.degrees()==[(0,31,13,0),(0,35,13,0),(0,31,14,0)][i-1]
        out.append(q)
    return out

def rectangular(q):
    # Row i, column j gives [v^i z^j]q, low degrees first.
    t=[[0]*(q.degree(z)+1) for _ in range(q.degree(v)+1)]
    for (a,j,i,k),n in q.items():
        assert a==k==0
        t[i][j]=int(n)
    return t
