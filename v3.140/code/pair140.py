"""Two cubic determinants from the rescaled endpoint variables, over Z."""
import limit
from flint import fmpz_mpoly_ctx

ctx = fmpz_mpoly_ctx.get(("t","r","z","w","x","y","u","v","s","a"))
t,r,z,w,x,y,u,v,s,a = ctx.gens()    # s and a stand for S and T



def exact(f,g):
    q,m = divmod(f,g)
    assert not m and q*g==f
    return q


def coeff(f,key,k):
    j=ctx.names().index(key)
    return ctx.from_dict({e[:j]+(0,)+e[j+1:]:c for e,c in f.to_dict().items() if e[j]==k})


def row(f):
    A,B,C = coeff(f,"s",1),coeff(f,"a",1),f.subs({"s":0,"a":0})
    assert A*s+B*a+C==f
    assert all(p.degrees()[-2:]==(0,0) for p in (A,B) if p)
    assert not C.subs({"r":0})
    return A,B,C


def det(A,B,C):
    return sum(A[j]*(B[(j+1)%3]*C[(j+2)%3]-B[(j+2)%3]*C[(j+1)%3]) for j in range(3))


def subst(f):
    # Substitute u=(1+2z)/(1-2z) and its reflection, returning numerator and denominator.
    nu,du,nv,dv=1+2*z,1-2*z,1+2*w,1-2*w
    i,j=f.degrees()[6:8]
    ans=0
    for e,c in f.to_dict().items():
        k,m=e[6:8]
        ans+=ctx.from_dict({e[:6]+(0,0)+e[8:]:c})*nu**k*du**(i-k)*nv**m*dv**(j-m)
    return ans,du**i*dv**j


def minors():
    b=2*z*w
    K=t-1
    p,q=z*x,w*y
    alpha,beta=r*u*p,1-r*v*q
    I,L=t*K+r*((1-t)*x+t*q),t*K+r*((1-t)*p+t*y)
    # F, H, J below are multiplied by b.
    F0,F1=b*beta*s,b*(1-alpha)*a
    H0,H1=-w*(1-r*v**2*y)*s,-v*F1
    J0,J1=-u*F0,-z*(1-r*u**2*x)*a
    def quad(c,d):
        return b*t*K+c*(1-t)+d*t
    F,H,J=quad(F0,F1),quad(H0,H1),quad(J0,J1)
    # First residual multiplied by bw, second by bz.
    P=w*(J*L-(t-alpha)*F*K)-I*(b*(1-t)*J0+t*J1)
    Q=z*(H*I-(t-beta)*F*t)-L*((1-t)*H0+b*t*H1)
    # Endpoint ratios after cancellation, H0/F0 and J1/F1.
    assert 2*beta*z*H0==(r*v**2*y-1)*F0 and J0==-u*F0
    assert 2*(1-alpha)*w*J1==(r*u**2*x-1)*F1 and H1==-v*F1
    assert P.compose(1-t,r,w,z,y,x,v,u,a,s)==Q
    assert Q.compose(1-t,r,w,z,y,x,v,u,a,s)==P
    assert P.degrees()[0]<=3 and Q.degrees()[0]<=3
    assert all(not f.subs({"t":j}) for j in (0,1) for f in (P,Q))
    A,B=row(coeff(P,"t",3)),row(coeff(Q,"t",3))
    U,V=row(-coeff(P,"t",1)),row(-coeff(Q,"t",1))
    assert all(f.degrees()[1]<=1 for f in A+B if f)
    assert all(f.degrees()[1]<=2 for f in U+V if f)
    def act(C):
        return C[0]*s+C[1]*a+C[2]
    assert P==t*K*(t*act(A)+act(U)) and Q==t*K*(t*act(B)+act(V))
    assert coeff(U[0],"r",2)==b*w*(b-1)*u*v*w*y**2
    assert coeff(U[1],"r",2)==-z*(b-1)*u**2*x**2*(z*w+1)
    assert coeff(V[0],"r",2)==-w*(b-1)*v**2*y**2*(z*w+1)
    assert coeff(V[1],"r",2)==b*z*(b-1)*u*v*z*x**2
    assert U[2]==b*w*r*(1-u)*p and V[2]==b*z*r*x
    assert A[0]==b*w*(u+1-2*u*z)*beta
    assert B[1]==-b*z*(v+1-2*v*w)*(1-alpha)
    def eval_inv(f,g):
        return g*coeff(f,"r",0)+coeff(f,"r",1)
    assert 2*w*z**2*eval_inv(B[0],v*q)==-b*z*(v*q)*(v-w)*(z-1)
    assert 2*w**2*z*eval_inv(A[1],u*p)==b*w*(u*p)*(u-z)*(w-1)
    for row3 in U,V:
        d=det(A,B,row3)
        assert not d.subs({"r":0}) and d.degrees()[1]<=4
    print("Endpoint ratios, reflection, four rows and both degree bounds verified.")
    D=det(A,U,V)
    E=2*u*z-u+2*z+1
    scale=(b*w)**2*(b*z)
    assert 4*w*w*z*coeff(D,"r",1)==scale*x*(w+1)*(2*w-1)*(z-1)*E
    assert 2*z*coeff(det(B,U,V),"r",1)==-(b*w)*(b*z)**2*x*(z-1)*(2*v*w-v-1)*E
    num,den=subst(coeff(D,"r",2))
    f=exact(4*z*z*w*w*(1-2*z)*(2*w-1)*num,den*scale*x*y*(z-1))
    assert f.degrees()[2:4]==(4,4) and len(f)==14
    assert f==(64*z**4*w**4+32*z**4*w**3+32*z**3*w**4+4*z**3*w+16*z**2*w**4
               +32*z**2*w**3+12*z**2*w**2+16*z**2*w+4*z**2+4*z*w**3
               +3*z*w-2*z-2*w+1)
    print("Both linear coefficients and the reduced (4,4) equation verified.")
    return f


def obstruction():
    P,Q=1-2*z,1-2*w
    m,n=1+2*z,1+2*w
    def k(Z):
        return 12*Z**3+4*Z**2-Z+2
    assert P**2+m**2+(P-2*m)*P*z==k(z)
    assert Q**2+n**2+(Q-2*n)*Q*w==k(w)
    assert 2*m*z-m+(2*z+1)*P==0 and 2*n*w-n+(2*w+1)*Q==0
    den=k(z)*k(w)
    X,Y=P**2*k(w),Q**2*k(z)
    p,q=z*X,w*Y
    up,vq=z*m*P*k(w),w*n*Q*k(z)
    ux,vy=m**2*k(w),n**2*k(z)
    assert X+ux+p-2*up==Y+vy+q-2*vq==den
    ell=den+p+q-2*X-2*Y
    K=t-1
    I,L=t*K+r*((1-t)*X+t*q),t*K+r*((1-t)*p+t*Y)
    Fp=exact(L**2*(r*ux-t)+(t-r*up)**2*I*K,r*t)
    Fq=exact(I**2*(K+r*vy)-(K+r*vq)**2*L*t,r*K)
    D=Fp-Fq
    aa,bb,cc,dd=[exact(f.subs({"t":i}),r) for f in (D,Fq) for i in (0,1)]
    h,j=coeff(D,"t",2),coeff(Fq,"t",2)
    Z=h*(j+ell)-ell*r*(bb-aa)
    F,G,J=h*(aa*dd-bb*cc)-ell*aa*bb,aa*Z-h**2*cc,bb*(Z+ell*h)-h**2*dd
    F0,G0,J0=[f.subs({"r":0}) for f in (F,G,J)]
    test=den*F0*(J0-G0)-coeff(h,"r",1)*G0*J0
    g=exact(test,64*P**2*Q**2*den**4)
    assert g.degrees()[2:4]==(15,15) and len(g)==250
    print("Constant-term identity specialized to the (15,15) equation.")
    return g


if __name__=="__main__":
    f,g=minors(),obstruction()
    reflected=f.compose(t,r,w,z,x,y,u,v,s,a)
    A,B=f.resultant(reflected,"w"),f.resultant(g,"w")
    assert A.degrees()[2]==28 and B.degrees()[2]==118
    d=A.gcd(B)
    assert exact(d,d.content())==z**4
    print("Two integer resultants of degrees 28 and 118 have primitive gcd z^4.")
