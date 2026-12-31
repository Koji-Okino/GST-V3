"""Derive the affine constraints and compare three determinants on all charts."""
from unit145 import constraints, exact, f, u, v, w, t, r, minors
from flint import fmpz_mpoly_ctx
R=fmpz_mpoly_ctx.get(('T','R','U','V','P','Q','X','Y'))
T,Rr,U,V,P,Q,X,Y=R.gens()
s=(1+U**2)*X+(1-2*U)*P
s2=(1+V**2)*Y+(1-2*V)*Q
K=T-1
I=T*K+Rr*((1-T)*X+T*Q)
L=T*K+Rr*((1-T)*P+T*Y)
A=T-Rr*U*P
B=K+Rr*V*Q
W=Rr*U**2*X-T
Vv=K+Rr*V**2*Y
Z=X+U*(U-2)*P
Zp=Y+V*(V-2)*Q
def cf(f,i,j):return R.from_dict({e[:i]+(0,)+e[i+1:]:a for e,a in f.terms() if e[i]==j})
E,Dg,Tot,B0=constraints(U,V,P,Q,X,Y)
B1=Tot-B0
F=Rr*((1-T)*U**2*P-T*V**2*Q)
e1=exact(A*A*K*K-T*I*Vv-L*F,Rr*T*K)
e2=exact(B*B*T*T+K*L*W+I*F,Rr*T*K)
assert e1==(Z+Zp-s2)*T+Rr*B0-Z
assert e2==-(Z+Zp-s)*T+Rr*B1+Z-s
assert E==(s-Z)*B0-Z*B1
Pa=exact(L*L*W+A*A*I*K,Rr*T)
Qa=exact(I*I*Vv-B*B*L*T,Rr*K)
Da=Pa-Qa
a,b,c,d=[exact(G.subs({'T':n}),Rr) for G in [Da,Qa] for n in [0,1]]
j=cf(Qa,0,2);h=cf(Da,0,2)
m=-cf(a,1,0)
n=-cf(b,1,0)
ell=s+P+Q-2*X-2*Y
C=(j+ell)*s-ell*Rr*(n-m)
G=m*C-c*s*s
J=n*(C+ell*s)-d*s*s
assert G.degrees()[1]==J.degrees()[1]==1
assert Dg*s==cf(G,1,0)*cf(J,1,1)-cf(J,1,0)*cf(G,1,1)
print("Affine constraints of Section 3 agree by formal expansion")
M=[[],[],[],[],[]]
alpha=Rr*U*P
beta=1-Rr*V*Q
for NN,OO in [(Rr*U*X*K,-K*beta),(T*(alpha-1),T*Rr*V*Y),(T*K,T*K)]:
    rho=(L*OO*W+2*A*B*K*NN)%I
    eta=(I*NN*Vv-2*A*B*T*OO)%L
    M[0].append(exact(rho.subs({'T':0}),Rr**2*X))
    M[1].append(exact(eta.subs({'T':1}),Rr**2*Y))
    M[2].append(Q*M[0][-1]-exact(rho.subs({'T':1}),Rr**2))
    M[3].append(P*M[1][-1]-exact(eta.subs({'T':0}),Rr**2))
M[4]=[2*(Rr*U*X+beta),-2*(Rr*V*Y+1-alpha),Rr*((1+U**2)*X-Q)-2*beta]
from itertools import permutations
Dets=[sum((-1)**sum(j>i for a,i in enumerate(order) for j in order[:a])*M[j][order[0]]*M[k][order[1]]*M[l][order[2]] for order in permutations(range(3))) for j,k,l in [(2,3,4),(2,4,0),(3,4,1)]]
sf=f(u)*f(v)
p=((1+u*u)*w-1)*f(v)
q=((1+v*v)*(1-w)-1)*f(u)
x=sf*w+(2*u-u*u)*p
y=sf*(1-w)+(2*v-v*v)*q
for u1,v1,p1,q1,x1,y1 in [(u,v,p,q,x,y),(u,v,w,u*u*v*v-1,f(v)+(2*u-u*u)*w,u*u*f(v)+(2*v-v*v)*(u*u*v*v-1)),(u,1-u,w,v,1+(2*u-u*u)*w,u*u+(1-u*u)*v)]:
    res=minors(u1,v1,p1,q1,x1,y1)
    assert [d.compose(t,r,u1,v1,p1,q1,x1,y1) for d in Dets]==list(res)
print("All 9 determinant identities agree with direct polynomial division")
