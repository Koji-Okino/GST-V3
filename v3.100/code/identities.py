"""Algebraic steps for the compressed kernel and the affine pencil."""
import limit
from sympy import symbols, expand, Poly, cancel
def eq(x,y=0):
    assert expand(x-y)==0
A,B,F,G,H,I,J,K,L,N,O=symbols('A B F G H I J K L N O')
r,s,beta,alpha,x,y,z,w,u,v,lam=symbols('r s beta alpha x y z w u v lam')
W1,W2=beta*x-alpha,beta*y-alpha
# D3 and D4 represent Theta_3 and Theta_4 in (6).
D3,D4=beta*(x+y+w)-2*alpha,beta*(x+y+z)-2*alpha
eq(D3-W1-W2,beta*w)
eq(D4-W1-W2,beta*z)
eq(2*W1-D3,beta*(x-y-w))
eq(D4-2*W2,beta*(x-y+z))
W1,W2=-u*F*G*H*L*N*O,-v*F*I*J*K*N*O
D3,D4=-r*F*H*I*K*L*O,-s*F*G*I*J*L*N
eq(2*W1-D3,F*H*L*O*(r*I*K-2*u*G*N))
eq(D4-2*W2,F*I*J*N*(2*v*K*O-s*G*L))
eq(D4-D3,F*I*L*(r*H*K*O-s*G*J*N))
T=u*G*H*L+v*I*J*K
R=H*K
S=G*J
eq(D3-W1-W2,F*O*(-r*R*I*L+T*N))
eq(D4-W1-W2,F*N*(-s*S*I*L+T*O))
eq(R*(-r*R*I*L+T*N)-S*(-s*S*I*L+T*O),
   I*L*(-r*R**2+s*S**2+lam*T)+T*(R*N-S*O-lam*I*L))
print('Both product identities, two beta identities and the difference of squares checked.')
t,a,b,f,h,i,j,l,n,o=symbols('t a b f h i j ell n o')
D=n-o
la=h-j-1+D
rev={A:1-a*t,B:1-b*t,F:1+f*t,G:1,H:1+h*t,I:1+i*t,J:1+j*t,
     K:1-t,L:1+l*t,N:1+n*t,O:1+o*t}
def first(p):
    return expand(p.subs(rev)).coeff(t,1)
X=first(A*B*F*G*J*O-B*H*J*L*N)
Y=first(A*B*F*H*K*N-A*H*I*J*O)
eq(X,f-a-h-l-D)
eq(Y,f-b-1-i-j+D)
eq(X-Y,i-l+b-a-D-la)
eq(first(H*K*O-G*J*N)+2*D,la)
eq(first(H*K*N-G*J*O),la)
eq(first(I*J*K-G*H*L)+2+b-a-2*D,X-Y)
assert X.diff(a)==-1 and Y.diff(a)==0 and Y.diff(b)==-1 and X.diff(b)==0
print('Reversal at infinity, four cofactor slopes and two independent affine coefficients checked.')
from model import model, auxiliary, a as aa, b as bb, f as ff, h as hh, i as ii
from model import j as jj, ell as ll, n as nn, o as oo, Y as eta
polys=model()
gx,gw,qx,qz=auxiliary()[0]
def deg(p):
    return max(sum(ex[1:-4]) for ex in p)
assert max(deg(gx-eta*gw),deg(qx-eta*qz))==5
def shortened():
    from model import t, A,B,F,G,H,I,J,K,L,N,O,at
    YG= B*F*K*N-I*J*O
    XK= A*F*G*O-H*L*N
    ng=at(H*YG.diff(t),0)
    dg=at(B*F*J*O,0)
    nq=at(J*XK.diff(t),1)
    dq=at(A*F*H*N,1)
    assert gx==at((A*H).diff(t)*YG,0)+at(A,0)*ng and gw==at(A,0)*dg
    assert qx==at((B*J).diff(t)*XK,1)+at(B,1)*nq and qz==at(B,1)*dq
    assert deg(ng-eta*dg)==deg(nq-eta*dq)==4
    assert all(x.degree(aa)==0 for x in (ng,dg))
    assert all(x.degree(bb)==0 for x in (nq,dq))
    print('Product rule and both degree-four tangent equations verified.')
shortened()
for name,var,sub in [('ordinary',aa,ff-hh-ll-nn+oo-eta*(ff-bb-1-ii-jj+nn-oo)),
                     ('infinite',bb,ff-1-ii-jj+nn-oo)]:
    out=[p.compose(var,sub) for p in polys]
    assert len(out)==18 and max(p.degree(var) for p in out)==0
    assert max(map(deg,out))==4
    print(name,'pencil chart: 18 equations, degree at most 4 after linear elimination.')
assert 7**16==33232930569601 and 7**15==4747561509943
print('Individual finite tangents',7**16,'and pencil',7**15)
