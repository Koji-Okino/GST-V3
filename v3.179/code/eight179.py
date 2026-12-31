"""Quartic pencil, integral determinants and degree-preserving restriction."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from sympy import symbols, Poly, rem, linear_eq_to_matrix
from flint import fmpz_mpoly_ctx
import flint as fl
import itertools

def pencil():
    t,a,b,c,d,x,y,k=symbols('t a b c d x y k')
    P=t**2+a*t+1;R=t**2+b*t+c;Q=t**2+x*t-c*d;S=t**2+y*t+d
    def bar(U):return U.subs(t,-t)
    M=[]
    for W,Z in ((2*k*R**2*bar(S)-t**2*Q,P),(k*P**2*bar(Q)-t**2*S,R)):
        T=Poly(rem(W,Z,t),t)
        for i in range(2):M.append(T.nth(i))
    A,v=linear_eq_to_matrix(M,[x,y,d]);B=A.row_join(-v)
    # The last column homogenizes the constant with h.
    def fp(z):
        return ctx.from_dict({m:int(v) for m,v in Poly(z,k,a,b,c).terms()})
    return [[fp(z) for z in row] for row in B.tolist()]

def exact(f,g):
    q,r=divmod(f,g)
    assert not r and q*g==f
    return q

ctx=fmpz_mpoly_ctx.get(['k','a','b','c'])
k,a,b,c=ctx.gens()
M=pencil()
def det(m):
    if len(m)==1:return m[0][0]
    return sum((-1)**j*x*det([r[:j]+r[j+1:] for r in m[1:]]) for j,x in enumerate(m[0]))
def col(i):
    rows=M[:i]+M[i+1:]
    return [(-1)**(i+j)*det([r[:j]+r[j+1:] for r in rows]) for j in range(4)]
def norm(a,c,u,v): return u*u*c-a*u*v+v*v
def rs(a,c,x,d,h):return norm(a,c,x-a*h,d-c*h)
Res=rs(a,1,b,c,1)
Other=rs(a,1,-b,c,1)
F=exact(det(M),c)
assert F.degrees()[0]==4 and len(F)==233
def tr(z):return list(map(list,zip(*z)))
def adj(z):return [[(-1)**(i+j)*det([r[:i]+r[i+1:] for r in z[:j]+z[j+1:]]) for j in range(4)] for i in range(4)]
def mult(z,u):return [[sum(x*y for x,y in zip(r,c)) for c in tr(u)] for r in z]
def reduceMat(z):
    kx=[r[:] for r in z]
    d=ctx.constant(1);ind=list(range(len(z[0])))
    for j in range(min(len(z),len(z[0]))):
        target=[(len(kx[i][t]),i,t) for i in range(j,len(z)) for t in range(j,len(z[0])) if kx[i][t]]
        assert target
        _,i,t=min(target)
        kx[i],kx[j]=kx[j],kx[i]
        ind[t],ind[j]=ind[j],ind[t]
        for r in kx:r[t],r[j]=r[j],r[t]
        h=kx[j][j]
        assert h
        for r in kx[j+1:]:
            for t in range(j+1,len(r)):r[t]=exact(h*r[t]-r[j]*kx[j][t],d)
            r[j]=ctx.constant(0)
        d=h
    return kx,ind
J=[[e.subs({0:0}) for e in r] for r in M];K=[[e.derivative(0) for e in r] for r in M]
assert det(K)==-8*c*Res**4 and det(J)==-c**2*(c**2+1)
T=[[exact(e,2*c*Res**2) for e in r] for r in mult(adj(K),J)]
print("Quartic terms",len(F),"and polynomial matrix T verified.")

# Twice the norm difference on the diagonal.
I=[[ctx.constant(int(i==j)) for j in range(4)] for i in range(4)]
inds=list(itertools.combinations_with_replacement(range(4),2))
def matrix(U):return [U[i][j]+(U[j][i] if j!=i else 0) for i,j in inds]
def outer(x,y):return [[u*v for v in y] for u in x]
def sub(A,B):return [[u-v for u,v in zip(r,s)] for r,s in zip(A,B)]
W=[matrix(sub(outer(J[i],K[j]),outer(J[j],K[i]))) for i,j in itertools.combinations(range(4),2)]
def L(m,c0,u,v):return [[2*c0*i*j-m*(i*l+k*j)+2*k*l for j,l in zip(u,v)] for i,k in zip(u,v)]
def normmatrix(s):
    Pn=L(a,1,[1,0,0,-a],[0,0,-c,-1]);Rn=L(b,c,[0,1,0,-b],[0,0,1,-c])
    return [[x-4*s*y for x,y in zip(r,t)] for r,t in zip(Pn,Rn)]
def mak(s):
    Z=normmatrix(s)
    t2=mult(T,T)
    return W+[matrix(mult(tr(i),mult(Z,j))) for i,j in [(I,I),(I,T),(T,T),(T,t2)]]

def residual(sign):
    # Determinant up to sign by fraction-free elimination.
    raw=reduceMat(mak(sign))[0][-1][-1]
    factor=c**5*Res**8*Other**2*(c*c+1)**(2 if sign==1 else 3)
    z=exact(raw,factor)
    const=int(z.content())
    assert const==2**13
    z=exact(z,ctx.constant(const))
    assert (z.total_degree(),len(z))==((18,257) if sign==1 else (16,207))
    print("Sign",sign,"absolute content",const,"degree",z.total_degree(),"terms",len(z))
    return z

prime=1009
line_ring=fl.nmod_mpoly_ctx.get(['k','u'],prime)
kk,u=line_ring.gens()
def proj(z,A1=115,B1=-249,C1=251):
    nv=[kk,A1*u-354,B1*u+26,C1*u+282]
    return sum(int(val)%prime*nv[0]**i*nv[1]**j*nv[2]**d*nv[3]**e for (i,j,d,e),val in z.terms())
f=proj(F)
aa,bb,cc=map(proj,[a,b,c])
def mono(L,H,X,C):
    U,V=L[-1],0
    for i,z in enumerate(reversed(L[:-1]),1):
        U,V=z*H**i-C*V,H*U-X*V
    return U,V
def prod(x,y):
    return [sum(x[i]*y[j] for i in range(len(x)) for j in range(len(y)) if i+j==n) for n in range(len(x)+len(y)-1)]
def extra(aa,bb,cc,x,y,d,h):
    m=[d,y,h]
    u,v=mono(prod(prod(m,m),[cc,-bb,1]),h,x,-cc*d)
    p,q=mono([0,0,1,aa,1],h,x,-cc*d)
    return u*q-v*p

X,Y,D,H=col(0)
g=extra(aa,bb,cc,*map(proj,[X,Y,D,H]))
assert f.degrees()[0]==4 and g.degrees()[0]==35
# Pad to formal degrees 4 and 36.
Bline=f.resultant(g,0)*proj(-8*Res**4)**(36-g.degrees()[0])
print("Line degrees of F, G and B",f.degrees(),g.degrees(),Bline.degrees())
for sign in (1,-1):
    Z=residual(sign)
    z=proj(Z)
    assert z.degrees()==(0,Z.total_degree()) and z.gcd(Bline)==1
    print("Preserved degree",Z.total_degree(),"gcd 1")
for w in (469,540):
    assert (w*w+1)%prime==0
    def sample(z):
        return sum(int(v)*kk**i*2**j*3**d*w**e for (i,j,d,e),v in z.terms())
    z=exact(sample(F),kk)
    assert z.degrees()==(3,0) and sample(Res) and sample(Other)
    for sign in (1,-1):
        U=rs(a,1,X,-c*D,H)-4*sign*rs(b,c,Y,D,H)
        assert z.gcd(sample(U))==1
    print("c =",w,"degree 3, both gcds 1")

# Cross-check the padded resultant by a norm on the degree-four algebra.
# Reduce powers of t separately instead of the descending Horner loop.
def norm_check():
    def specialize(z,point):
        coeffs=[0]*(z.degrees()[0]+1)
        for (i,j),v in z.subs({1:point}).terms():
            assert not j
            coeffs[i]=int(v)
        return fl.nmod_poly(coeffs,prime)
    def remrow(coeffs,rows,H):
        n=len(coeffs)-1
        return [sum(z*rows[i][j]*H**(n-i) for i,z in enumerate(coeffs)) for j in (0,1)]
    cols=[proj(t) for t in col(0)]
    num=0
    assert Bline.degrees()==(0,687)
    for point in range(prime):
        f0=specialize(f,point)
        if f0.degree()!=4:
            continue
        a0,b0,c0=[(r*point+s)%prime for r,s in [(115,-354),(-249,26),(251,282)]]
        X,Y,D,H=[specialize(t,point) for t in cols]
        rows=[(1,0)]
        for i in range(6):
            p,q=rows[-1]
            rows.append((c0*D*q,H*p-X*q))
        us=[D*D,2*D*Y,Y*Y+2*D*H,2*Y*H,H*H]
        extended=[0,0]+us+[0,0]
        cs=[c0*extended[i+2]-b0*extended[i+1]+extended[i] for i in range(7)]
        p,q=remrow(cs,rows,H)
        r,s=remrow([0,0,1,a0,1],rows,H)
        g0=p*s-q*r
        t=fl.nmod_poly([0,1],prime)
        mat=[[(g0*t**i%f0)[j] for j in range(4)] for i in range(4)]
        value=fl.nmod_mat(mat,prime).det()*f0[4]**36
        assert value==specialize(Bline,point)[0]
        num+=1
    assert num==1009
    print("Padded resultant equals the quartic norm times the leading power at",num,"regular points.")
norm_check()
