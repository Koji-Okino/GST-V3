"""Check the scheme map and the eliminated coefficients by polynomial identities."""
import limit
if not __debug__:
    raise RuntimeError("Run without -O or -OO.")
from sympy.polys.rings import ring
from sympy import ZZ
R,t,a,b,f,h,i,X,j,l,Y,n,o,r,p=ring('t,a,b,f,h,i,X,j,l,Y,n,o,r,p',ZZ)
A,B,G,K=t-a,t-b,t,t-1
la=h-j-1+n-o
P=j+l+f-a+1-2*o
Q=h+i+f-b+2-2*n
pp,qq=2*t+P-2,2*t+Q
I,L=t*t+i*t+X,t*t+l*t+Y
I1,L1=X+i+1,Y+l+1
H,N=t*t+h*t+r*Q,t*t+n*t-r*X
J,O=t*t+j*t+p*P-j-1,t*t+o*t+p*L1-o-1
def c(F,k): return F.coeff_wrt(t,k)
def ev(F,k): return F.compose(t,k)
F=t*t+f*t
F-=c(J*L+A*F*K-G*O*pp,2)
assert c(F,0)==2*c(O,0)-c(J,0)-Y-j*l+a*f-a+f+o*(P-2)
E=H*K*N-G*J*O-la*I*L
D,Phi=A*I*O-B*L*N,A*I*O+B*L*N
U1=J*L+A*F*K-G*O*pp
U2=H*I+B*F*G-K*N*qq
def quotient(M,D):
    F=c(M,3)*t
    return F+c(M-F*D,2)
S=quotient(J*L-A*F*K,I)
Z=quotient(H*I-B*F*G,L)
U3=J*L-A*F*K-I*S
U4=H*I-B*F*G-L*Z
assert [u.degree(t) for u in (E,U1,U2,U3,U4)]==[3,1,2,1,1]
assert not ev(U1,1) and not ev(U2,0)
W,V=-t+i+2*b+1-2*(n-o),t-l-2*(n-o)-2*a
RJ=J*D-A*B*F*K*N-L*O*F*W
RH=H*D+A*B*F*G*O-I*N*F*V
assert RJ.degree(t)==RH.degree(t)==5
assert RJ-O*(A*I*J-B*G*N*pp-L*F*W)==-B*N*U1
assert G*RJ-L*(-A*(la*I**2-K*N*Z)-B*G*J*N-G*O*F*W)==A*K*N*U4-A*I*E
assert RH-N*(A*K*O*qq-B*L*H-I*F*V)==A*O*U2
assert K*RH-I*(B*(-G*O*S-la*L**2)+A*K*H*O-K*N*F*V)==-B*G*O*U3-B*L*E
z,w=A*B*F*H*K*N,A*B*F*G*J*O
x,y=w-B*H*J*L*N,z-A*H*I*J*O
assert (c(x,8),c(y,8))==(f-a-h-l-n+o,f-b-1-i-j+n-o)
assert z-w==A*B*F*(E+la*I*L)
assert not ev(L*(y-w)+A*H*F*Phi+A*H*I*O*U1,0)
assert not ev(I*(x-z)-B*J*F*Phi+B*J*L*N*U2,1)
Cg=la*L*qq-H**2
Cq=la*I*pp+J**2
assert G*(y-w)-A*I*K*N*Cg==A*I*(la*L*U2+H*E)+G*A*B*F*E
assert K*(x-z)+B*L*G*O*Cq==-B*L*(la*I*U1+J*E)-K*A*B*F*E
k1,k2=2*r*(h-r)-la*l,2*p*(j+2-p)+la*(i+2)
X1,X2=r*r*Q-la*Y,p*p*P+la*I1
assert ev(E,0)==X*X1 and ev(E,1)==-L1*X2
assert ev(Cg.diff(t),0)==-Q*k1-2*X1
assert ev(Cq.diff(t),1)==P*k2+2*X2
T,Tp=la*X-r*ev(Z,0),la*L1+p*ev(S,1)
assert r*ev(U4,0)-Y*T==X*X1
assert p*ev(U3,1)+I1*Tp==L1*X2
u,e,v,w=c(U2,2),c(E,3),c(RJ,5),c(RH,5)
assert [(g.diff(X),g.diff(Y)) for g in (u,e,v,w)]==[(1+2*r,2*p-1),(-r,-p),(1+2*r,2*p),(2*r,2*p-1)]
for g in (u-w-X,v-u-Y,2*e+v+w-u):
    assert not g.diff(X) and not g.diff(Y)
# The graph equations used to project to the dimension certificate.
aa,bb,d=h-r,j+2-p,i+2
Y1,Y2=2*aa*Y-r*Q*l,2*bb*I1-p*P*d
R0,R1=2*aa*X-l*ev(Z,0),-2*bb*L1+d*ev(S,1)
assert r*Y1==Y*k1-l*X1 and p*Y2==I1*k2-d*X2
assert l*T==r*R0-X*k1 and d*Tp==p*R1+L1*k2
K1,K2=aa*P*d,bb*Q*l
EE=e+r*I1+p*Y
assert 2*((K1+K2)*p*Y-K2*EE)==p*P*d*Y1-r*Q*l*Y2-2*e*K2
for g in (u,e,v,w,k1,k2): assert max(map(sum,g))==2
for g in (T,Tp,X1,X2,ev(U1,0),ev(U2,1),c(U3,0),c(U3,1),c(U4,0),c(U4,1),c(E,2),c(RJ,4),c(RH,4)): assert max(map(sum,g))==3
words=[''.join('1' if Y in row else '0' for row in ['ABFHKN','ABFGJO','ABFILM','AHIJO','BHJLN']) for Y in 'ABFGHIJKLMNO']
assert len(set(words))==12 and '00000' not in words
print('Exact scheme identities, degrees, pencil coefficients and elimination verified.')
print('Incidence:', ' '.join(words))
