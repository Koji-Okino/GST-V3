"""Row 5, the whole C branch. Exact integer calculation for GST v3.198."""
from pathlib import Path
from runpy import run_path
from itertools import combinations
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from flint import fmpz_mpoly_ctx as ctx
R=ctx.get(("x","y","a","z"))
x,y,a,z=R.gens()

# v=x+i*y and w=x-i*y. The matching factors are i*D*E, 2i*H*T and H^2+T^2.
c=x*x-y*y
f=2*x*y
s=x*x+y*y
H=(1-c)*z**2-c+s**2
T=f*(z**2-1)
D=H-T
E=H+T
al=1-c-f
bt=c-f-s**2
assert D==al*z**2-bt
J=lambda p,s=s:p**2-2*x*p+s
L=J(1)
C=-4*y*y
r1=(a-1)*C

# Interpolate Q at 1,v,w by grouping conjugate formal terms.
g=a*(2*x-4*s+2*s*x)-(2*c-4*s*x+2*s*s)
h=s*(a*(2-4*x+2*c)-(2*x-4*s+2*s*x))
Q=r1*J(z)-(g*z-h)*(z-1)
q0=r1*s-h
q1=-2*x*r1+g+h
q2=r1-g
assert Q==q0+q1*z+q2*z*z
r1=r1*L

# Here r1 is Q(1), U/D is I_j and Iv/J is I_l.
lam=2*q1-r1
U=lambda r:2*(al*q1*r+al*q0+bt*q2)
D0=lambda r:al*r**2-bt
Z=U(a)-L*C*D0(a)
Y=a*Z-lam*D0(a)
A=Z*z-Y
assert Y.degrees()[2]==Z.degrees()[2]==2
Iv=r1*J(z)-(a-z)*L**2*C
assert not Iv%(z-1)
Iv=Iv/(z-1)
assert Iv.degrees()[3]==1
assert not (z*Iv-Q*J(z).derivative('z')) % J(z)
assert z*U(z)-Q*D.derivative('z') == -2*z*q2*D
print("Selected principal parts and projected singleton equation verified.")
def coeff(P,idx,n):
    return R.from_dict({k[:idx]+(0,)+k[idx+1:]:v for k,v in P.to_dict().items() if k[idx]==n})

# NN is the numerator of h_j-h_k, divided by a-z below.
NN= (U(z)*(z-1)-r1*D)*A-lam*Z*(z-1)*D
assert not NN%(a-z)
NN=NN/(a-z)
Kj=D*E
Kl=H**2+T**2
Kj1=Kj.derivative('z')/z
Kl1=Kl.derivative('z')/z

# Clear (z-1)^2 A in the determinant identity. In the j term i^2=-1.
Jj=E*U(z)*(z-1)+Kj*(r1+4*q2*(z-1))-Q*Kj1*(z-1)
Jl=Kl*(r1*J(z)+Iv*(z-1)+4*q2*(z-1)*J(z))-Q*Kl1*(z-1)*J(z)
kh=-4*f*f*(1-2*c+s*s)**2
p1=-E*NN*((a-z)*Jj-lam*Kj*(z-1))
p2=-Kl*L**2*C*(A*((a-z)*Jl-lam*Kl*(z-1)*J(z))+(a-z)*lam*Z*Kl*(z-1)*J(z))/(J(z)**2)
p3=-8*kh*Q**2*A*(z-1)**2
F=p1+p2+p3
# Check again by clearing the denominators of (36) of v3.197 directly.
den=(z-1)*D*J(z)*(z-a)*A
ij=U(z)*(den/D)
ik=r1*(den/(z-1))
il=Iv*(den/J(z))
pole=lam*(den/(z-a))
poleB=lam*Z*(den/A)
direct=(-Kj*(ij-ik-poleB)*(Kj*(ij+ik+4*q2*den+pole)-Q*Kj1*den)
        -Kl*(ik-il)*(Kl*(ik+il+4*q2*den+pole+poleB)-Q*Kl1*den)
        -8*kh*Q**2*den**2)
assert F*(D*J(z)*(z-a))**2*A == direct
F=F/(64*y*J(-1)*(z-1)**2*x**3*L**4)
assert F.degrees()[2:] == (4,5)
print("Cleared determinant: degree 4 in a and 5 in z.")

def row(q,n=5):
    return [coeff(q,2,j) for j in range(n)]
R5=[row(coeff(F,3,i)) for i in range(6)]
def det(m):
    cache={():R.constant(1)}
    for i,line in enumerate(m):
        nxt={}
        for ids in combinations(range(len(m)),i+1):
            q=sum((-1)**(i+j)*line[k]*cache[ids[:j]+ids[j+1:]] for j,k in enumerate(ids))
            nxt[ids]=q
        cache=nxt
    return q

sc=ctx.get(("s","t"))
s,t=sc.gens()
def strip(p,fac):
 assert p
 for f in fac:
    while not p%f:p=p/f
 return p/p.content()
def reduce1(m):
 m=strip(m,[x,y,J(-1),L,x*x+y*y])
 m=sc.from_dict({(int(i),int(j)):k for (i,j,l,b),k in m.to_dict().items()})
 D=1+s*s+t*t-2*s
 X=1-s*s-t*t
 df=m.to_dict()
 powers=[X**i for i in range(m.degrees()[0]+1)]
 p=sc.constant(0)
 for k in range(m.total_degree()+1):
    h=sum(df.get((k-j,j),0)*powers[k-j]*(2*t)**j for j in range(max(0,k-m.degrees()[0]),min(m.degrees()[1],k)+1))
    p=p*D+h
 p=strip(p,[D])
 out=[]
 for parity in [0,1]:
    b=sc.from_dict({(i,(i+j)//2):co for (i,j),co in p.to_dict().items() if (i+j)%2==parity})
    if not b: continue
    D=1+s*s
    b=strip(b,[t,D,t*D-1,(1+t*D)**2-4*t*s*s])
    n=b.degrees()[1]
    g=sum(sc.from_dict({(i,0):co for (i,j),co in b.to_dict().items() if j==k})*(1+t)**k*D**(n-k) for k in range(n+1))
    g=strip(g,[D])

    out.append(g)
 return out

# Columns are ascending powers of a, interpreted homogeneously.
R6=[v for r in R5[:3] for v in (r+[0],[0]+r)]
P0,P1=reduce1(det(R5[:5]))
P2=reduce1(det(R6))[0]
degrees=[f.degrees() for f in (P0,P1,P2)]
assert degrees==[(12,11),(11,11),(22,18)]
print("Projected bidegrees:",degrees)
r1=P0.resultant(P1,'t')
r2=P0.resultant(P2,'t')
assert (r1.degrees(),r2.degrees())==((165,0),(413,0))
g=r1.gcd(r2)
assert g/g.content()==(1+s*s)**5
print("Resultant degrees 165 and 413. Primitive gcd (s^2+1)^5.")
print("Row 5 excluded when C is a whole fiber.")

# Ten checks against the unreduced weighted sum of squares. Two each in the
# affine chart, at a=infinity, at alpha=0, at beta=0 and at b=infinity.
from flint import nmod
prime=65537
M=lambda h:nmod(h,prime)
i=M(256)
assert i*i==-1
def calc(group,X,Y,a0,a1,z):
 v=X+i*Y; w=X-i*Y
 c=X*X-Y*Y; f=2*X*Y; s=X*X+Y*Y; al=1-c-f; be=c-f-s*s
 assert al or be
 B=(v-w)**2
 L=(1-v)*(1-w)
 nodes=[M(1),v,w]
 q0=q1=q2=M(0)
 for j,d in enumerate(nodes):
    p,q=[s for h,s in enumerate(nodes) if j!=h]
    h=d*(a0-a1*d)*(p-q)**2*(1 if not j else -1)
    q0+=h*p*q; q1-=h*(p+q); q2+=h
 Q=lambda z:q0+z*q1+z*z*q2
 r=Q(M(1)); lam=2*q1-r
 Z=2*(al*q1*a0+(al*q0+be*q2)*a1)-L*B*(al*a0*a0-be*a1*a1)
 Yb=2*(al*q0+be*q2)*a0-L*B*al*a0*a0+2*be*q1*a1+be*L*B*a1*a1
 if a1:
    A=a0/a1
    assert (A*Z-Yb)==lam*(al*A*A-be)
 else:
    assert Z==al*lam
    assert Yb==2*(al*q0+be*q2)-r*al
 assert lam and (not a1)==(group==1) and (not Z)==(group==4)
 assert (not al)==(group==2) and (not be)==(group==3)
 # Start directly at the unprojected sum of squares.
 Ax=(z*z-v*v)*(1-w*w)
 Bx=(z*z-w*w)*(1-v*v)
 ap=2*z*(1-w*w); bp=2*z*(1-v*v)
 Ks=[i*(Ax*Ax+Bx*Bx)/2,(Ax*Ax-Bx*Bx)/2,Ax*Bx]
 Ks1=[i*(Ax*ap+Bx*bp),Ax*ap-Bx*bp,Ax*bp+Bx*ap]
 kap2=((1-v*v)*(1-w*w)*(v*v-w*w))**2
 assert sum(k*k for k in Ks)==0 and sum(k*k for k in Ks1)==4*kap2*z*z
 IJ=2*al*Q(z)/(al*z*z-be)-2*q2
 Is=[IJ,r/(z-1),sum(Q(p)/(p*(z-p)) for p in [v,w])]
 ZZ=Z*z-Yb
 Ts=[Q(z)*kp/(z*k)-2*ii-4*q2-lam*a1/(a1*z-a0)+sign*lam*Z/ZZ for k,kp,ii,sign in zip(Ks,Ks1,Is,[1,-1,-1])]
 h1=(sum(k*k*tt*tt for k,tt in zip(Ks,Ts))-36*kap2*Q(z)**2)*ZZ/(256*Y*X**3*(1+v)*(1+w)*L**4)
 h2=sum(M(int(co)%prime)*X**j*Y**k*a0**n*a1**(4-n)*z**l for (j,k,n,l),co in dat)
 assert h1==h2,(h1,h2)
 return h1
dat=[(list(map(int,ix)),co) for ix,co in F.to_dict().items()]
points=[
    (0, 6945, 62978, 13222, 1, 62698),
    (0, 59855, 6952, 38131, 1, 25878),
    (1, 45971, 9187, 1, 0, 3950),
    (1, 15893, 56142, 1, 0, 12023),
    (2, 40810, 4456, 12907, 1, 60634),
    (2, 7338, 59316, 36642, 1, 64398),
    (3, 58626, 58150, 22889, 1, 41252),
    (3, 11194, 45582, 63297, 1, 24699),
    (4, 32935, 12529, 32658, 1, 49585),
    (4, 14243, 25118, 20156, 1, 12659),
]
for case,*coords in points: calc(case,*map(M,coords))
print("Checks against the original determinant over F_65537:",len(points))


# Supplementary finite field check. This shares the initial identities,
# degree bounds, normalization factors and FLINT with the integer test.
def interpolate_check():
    from flint import nmod,nmod_mat,nmod_poly
    import random
    source={'P0':P0, 'P1':P1, 'P2':P2, 'r1':r1, 'r2':r2}
    P=1000000009
    from math import isqrt
    assert all(P%d for d in range(2,isqrt(P)+1))
    I=next(pow(n,(P-1)//4,P) for n in range(2,100) if pow(n,(P-1)//2,P)==P-1)
    M=lambda x:nmod(int(x),P)
    I=M(I)
    assert I**2==-1
    def matrix(a): return nmod_mat(a,P)
    def vand(v):
        return matrix([[M(t)**j for j in range(len(v))] for t in v])
    zs=[M(x) for x in range(11,17)]
    aa=[M(x) for x in range(21,26)]
    Zinv=vand(zs).inv()
    Ainv=vand(aa).inv().transpose()
    # Evaluate the original square sum on a grid in a and z, then
    # interpolate F. Here u is the coordinate called Y prime in the text.
    def raws(s,u):
        X=s*u
        v=(1+X+I*u)/(1-X-I*u)
        w=(1+X-I*u)/(1-X+I*u)
        x=(v+w)/2; y=(v-w)/(2*I)
        Jst=(1-X)**2+u**2
        L=(1-v)*(1-w)
        N=(1+v)*(1+w)
        B=(v-w)**2
        kap=((1-v*v)*(1-w*w)*(v*v-w*w))**2
        # D=(1+i)/2 A + (1-i)/2 B, A=(z²-v²)(1-w²), B=(z²-w²)(1-v²)
        D=lambda z: ((1+I)*(z**2-v*v)*(1-w*w)+(1-I)*(z**2-w*w)*(1-v*v))/2
        da=D(M(1))-D(M(0))
        values=[]
        for a in aa:
            Q=lambda z:(a-1)*B*(z-v)*(z-w)-v*(a-v)*(1-w)**2*(z-1)*(z-w)-w*(a-w)*(1-v)**2*(z-1)*(z-v)
            q1=(Q(M(1))-Q(M(-1)))/2
            q2=(Q(M(1))+Q(M(-1)))/2-Q(M(0))
            lam=2*q1-Q(M(1))
            ij=lambda z:2*da*Q(z)/D(z)-2*q2
            ik=lambda z:Q(M(1))/(z-1)
            il=lambda z:Q(v)/(v*(z-v))+Q(w)/(w*(z-w))
            Z=D(a)*(ij(a)-ik(a))
            b=a-lam*D(a)/Z
            row=[]
            for z in zs:
                A=(z*z-v*v)*(1-w*w)
                Bx=(z*z-w*w)*(1-v*v)
                dA=2*z*(1-w*w)
                dBx=2*z*(1-v*v)
                K=[I*(A*A+Bx*Bx)/2,(A*A-Bx*Bx)/2,A*Bx]
                Kp=[I*(A*dA+Bx*dBx),A*dA-Bx*dBx,A*dBx+dA*Bx]
                h=[ij(z)+2*q2+lam/(2*(z-a))-lam/(2*(z-b)),ik(z)+2*q2+lam/(2*(z-a))+lam/(2*(z-b)),il(z)+2*q2+lam/(2*(z-a))+lam/(2*(z-b))]
                f=sum((Q(z)*kp/z-2*o*k)**2 for o,k,kp in zip(h,K,Kp))-36*kap*Q(z)**2
                f*=Z*(z-b)/(256*y*x**3*N*L**4)
                row.append(f)
            values.append(row)
        F=(Zinv*matrix(values).transpose()*Ainv).tolist()
        d5=matrix(F[:5]).det()
        d6=matrix([part for r in F[:3] for part in (r+[0],[0]+r)]).det()
        # Explicit normalization for these two determinants, including content.
        return d5*Jst**21/(2**41*x**2*y**16*N**6*L**5),d6*Jst**32/(2**47*x**2*y**16*N**5*L**5)
    def evaluate(s,u):
        # Average and difference under inversion. Remove the known factors.
        a,b=raws(s,u)
        c,d=raws(s,-u)
        return [(a+c)/(2*u**12),(a-c)/(2*u**11),(b+d)*(1+s*s)**4/(2*u**14)]
    # Interpolate first in t=(1+s^2)u^2-1 and then in s. This compares
    # coefficients using the bidegrees established by the integer calculation.
    rng=random.Random(883)
    ss=[M(rng.randrange(1,P)) for _ in range(23)]
    us=[M(rng.randrange(1,P)) for _ in range(19)]
    assert len(set(map(int,ss)))==23 and len(set(int(u*u) for u in us))==19
    data=[]
    for s in ss:
        ts=[(1+s*s)*u*u-1 for u in us]
        data.append((vand(ts).inv()*matrix([evaluate(s,u) for u in us])).transpose().tolist())
    print("Sum of squares over F_1000000009, evaluations:",len(ss)*len(us)*2*len(aa)*len(zs))
    pvals=[]
    for q,key in enumerate(['P0','P1','P2']):
        co=(vand(ss).inv()*matrix([a[q] for a in data])).tolist()
        recovered={(i,j):int(v) for i,row in enumerate(co) for j,v in enumerate(row) if v}
        ref={(int(i),int(j)):int(v)%P for (i,j),v in source[key].to_dict().items() if int(v)%P}
        assert recovered==ref,key
        print('Matching polynomial, nonzero coefficients:',key,len(ref))
        pvals.append([nmod_poly(list(c),P) for c in list(zip(*co))[:1+int(degrees[q][1])]])
    # Independent univariate elimination by interpolated Sylvester determinants.
    def resultant(a,b):
        n,m=len(a)-1,len(b)-1
        return matrix([[0]*j+a[::-1]+[0]*(m-1-j) for j in range(m)]+[[0]*j+b[::-1]+[0]*(n-1-j) for j in range(n)]).det()
    def compute(q):
        p0=pvals[0]
        pi=pvals[q]
        bound=(len(p0)-1)*max(c.degree() for c in pi)+(len(pi)-1)*max(c.degree() for c in p0)
        x=range(bound+1)
        residues=matrix([[resultant([f(s) for f in p0],[f(s) for f in pi])] for s in x])
        R=nmod_poly(vand(x).solve(residues).transpose().tolist()[0],P)
        ref=source['r'+str(q)].to_dict()
        assert {i:int(c) for i,c in enumerate(R.coeffs()) if c}=={int(i):int(c)%P for (i,j),c in ref.items() if int(c)%P}
        print('Sylvester resultant, degree, evaluations:',q,R.degree(),bound+1)
        return R
    rr=compute(1).gcd(compute(2))
    assert rr==nmod_poly([1,0,1],P)**5
    print('Interpolated gcd (1+s^2)^5 confirmed.')

interpolate_check()
