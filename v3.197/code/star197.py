"""Exclude row 11 by three integral minors and two exact resultants.
Use the notation of Section 7. The initial Q, G, W, D constructions
are those of GST v3.195 and v3.196. No saved resultants are required.
"""
from pathlib import Path
from runpy import run_path
from functools import reduce
from math import prod

run_path(str(Path(__file__).resolve().with_name("limit.py")))
from flint import fmpz_mpoly_ctx

ctx = fmpz_mpoly_ctx.get(("u","v","w","a","b","z"))
u,v,w,a,b,z = ctx.gens()
Q = (u*(a-u)*(v-w)**2*(z-v)*(z-w)
     - v*(a-v)*(u-w)**2*(z-u)*(z-w)
     - w*(a-w)*(u-v)**2*(z-u)*(z-v))
q0 = Q.subs({"z":0})
q1 = Q.derivative("z").subs({"z":0})
q2 = Q.derivative("z").derivative("z")/2

def r(s):
    return q0/s + q1 + s*q2

assert r(u) == r(v)+r(w)
assert r(u)*(a-v)*(a-w) == (a-u)*(r(v)*(a-w)+r(w)*(a-v))
Y = -a*(v*v+w*w-v-w)+v*w*(v+w)-2*v*w
Z = a*(v+w-2*v*w)+v*w*(v+w)-(v*v+w*w)
det = Y.derivative("a")*Z - Z.derivative("a")*Y
assert det == -(1-v)*(1-w)*(v-w)**2*(v+w)
assert Y-Z == (1-a)*(v-w)**2
assert (w*Y-v*Z).compose(u,v,w,v,b,z) == 0
assert (v*Y-w*Z).compose(u,v,w,w,b,z) == 0
L = (u-v)*(u-w)
assert r(1)*(1-b)*(a-u)-r(u)*(u-b)*(a-1) == (a-u)*(1-u)*L*(b*Z-Y)
print("Interpolation and the three images of the projectivity verified.")

d = u*u*(v*v+w*w)-2*v*v*w*w
e = 2*u*u-v*v-w*w
H = (1-v*v)**2*(u*u-w*w)**2+(1-w*w)**2*(u*u-v*v)**2
J = (b+u)*(b+v)*(b+w)
N = ((r(-u)*(b+v)*(b+w)-r(-v)*(b+u)*(b+w)-r(-w)*(b+u)*(b+v))*(e*b*b-d)
     +2*(e*q1*b+e*q0+d*q2)*J)
assert N.degrees()[4] == 3

def coeff(P,idx,power):
    return ctx.from_dict({k[:idx]+(0,)+k[idx+1:]:c for k,c in P.to_dict().items()
                          if k[idx] == power})

F = sum(coeff(N,4,i)*Y**i*Z**(3-i) for i in range(4))
F1 = F.subs({"a":1})
assert F1 == -2*L*H*(w-1)**3*(v-1)**3*(v+w)**4
G = (F-F1)/((a-1)*L*(v+w))
S = [-v,-w,1]
M = sum(sign*r(s)*(s-a)*prod(Y-t*Z for t in S if t != s)
        for s,sign in zip(S,[1,1,-1]))
W = M/((a-1)*L)
assert G.degrees()[3] == W.degrees()[3] == 3

# The determinant at the selected root z=1.
lam = 4*q1 - r(u) - r(1)
mu = r(u) - r(1)
C = (v-w)**2
Delta = (1-v*v)*(1-w*w)
tau = (1-u)*(1-v)*(1-w)
S = (v*v-w*w)**2
assert Z-Y == (a-1)*C
A = r(u)*(1-v)*(1-w)-r(v)*(1-u)*(1-w)-r(w)*(1-u)*(1-v)
assert A == (a-1)*L**2*C
# A=tau*E, B=Delta*Theta
B = (2*r(1)*(2-v*v-w*w)-4*q2*Delta
     -2*r(v)*(1+v)*(1-w*w)-2*r(w)*(1+w)*(1-v*v))
Pp = (1+v)*(1+w)
D = (8*(1-u)**2*S*(r(1)/L)**2
     +(a-1)**2*L**2*C**2*Pp**2
     -(a-1)*(1-u)*C*Pp*B
     -(1-u)*Pp*Delta*(lam*C+mu*Z))
# Clear the original rational equation independently, including (1-b)=(Z-Y)/Z.
nume = (8*S*r(1)**2*tau**2*(1-a)*(Z-Y)
        - A*((B*tau-A*Delta)*Delta*(1-a)*(Z-Y)
             -lam*tau*Delta**2*(Z-Y)+mu*Z*tau*Delta**2*(1-a)))
assert nume == D*L**2*(1-v)**2*(1-w)**2*(1-a)*(Z-Y)
assert D.degrees() == (4,8,8,2,0,0) and len(D) == 745
print("Determinant equation at 1 verified. Quadratic in a, 745 terms.")

X=(z*z-v*v)*(1-w*w)
Y0=(z*z-w*w)*(1-v*v)
Kj=X*X-Y0*Y0
Kl=2*X*Y0
K2=4*Delta**2*S
Hj=Kj/(z-1)
Hl=Kl/((z-v)*(z-w))
bt=Z*z-Y
zu=z-u
pa=Hj*(1-u)*r(1)*C*((a-z)*(Hj*r(1)*zu+Kj*r(u)+4*q2*zu*Kj-Q*(Kj.derivative('z')/z)*zu)-lam*zu*Kj)
pb=Hl*L**2*C*((a-z)*(bt*(Kl*r(u)+Hl*(r(v)*(z-w)+r(w)*(z-v))*zu+4*q2*Kl*zu-Q*(Kl.derivative('z')/z)*zu)-mu*Z*Kl*zu)-lam*bt*Kl*zu)
dp=-8*K2*Q**2*zu**2*bt+pa-pb


# Two differences of principal parts. Both factors at a cancel.
assert (r(1)*zu-r(u)*(z-1))*bt+mu*Z*(z-1)*zu == (a-z)*(1-u)*r(1)*C
assert r(u)*(z-v)*(z-w)-(r(v)*(z-w)+r(w)*(z-v))*zu==(a-z)*L**2*C
assert Kj.derivative("z").subs({"z":1})**2==4*K2
assert Kj**2+Kl**2==(X**2+Y0**2)**2
assert (X**2+Y0**2).compose(u,v,w,a,b,u)==H
dd=dp/(L**2*C)
assert dd.degrees()==(4,12,12,3,0,7)
# Check the earlier quadratic independently at z=1.
assert dd.subs({"z":1})==-4*(a-1)*Delta**2*D
print("Full determinant numerator: z-degree 7, a-degree 3, u-degree 4.")

def symmetric(f):
    acc = ctx.constant(0)
    h = [ctx.constant(2),v]
    for n in range(2,f.degrees()[1]+1):
        h.append(v*h[-1]-w*h[-2])
    for (j,k,l,m,n,o),c in f.to_dict().items():
        if k<l: continue
        acc+=c*u**j*w**l*a**m*(1 if k==l else h[k-l])
    assert acc.compose(u,v+w,v*w,a,b,z)==f
    return acc

x,y=v,w
r2=x*x+y*y
ss=x*x-y*y
tt=2*x*y
# H/2=((1 - ss)u^2 - ss+r2^2)^2 - tt^2*(1-u^2)^2
num=ss+tt-r2**2
den=1-ss+tt
g4=[G,W,D,a*D,coeff(dd,5,0),coeff(dd,5,7)]
def symred(f):
    s=symmetric(f).compose(u,2*x,r2,a,b,z)
    return s
def step(f):
    f=symred(f)
    N=f.degrees()[0]//2
    ff=sum(coeff(f,0,i)*num**(i//2)*den**(N-i//2)*u**(i%2) for i in range(int(f.degrees()[0]+1)))
    return ff
def rows(f):
    f=step(f)
    r=[coeff(coeff(f,0,i),3,j) for i in range(2) for j in range(4)]
    T=r[4:]+r[:4]
    return [r,[num*x for x in T[:4]]+[den*x for x in T[4:]]]


assert symred(H)==2*(den*u**2-num)*((1-ss-tt)*u**2-ss+tt+r2**2)
allowed=[x,y,r2,1+r2-2*x,1+r2+2*x,num,den]
def strip(p,factors):
    assert p
    for g in factors:
        while not p%g:
            p=p/g
    return p/p.content()

def clearrow(row):
    h=reduce(lambda r,c:r.gcd(c),row)
    assert strip(h,allowed).total_degree()==0
    return [c/h for c in row]

def ddet(arr):
    # bareiss
    for i in range(len(arr)-1):
        d=arr[i][i]
        assert d
        for j in range(i+1,len(arr)):
            for k in range(i+1,len(arr)):
                temp=arr[j][k]*d-arr[i][k]*arr[j][i]
                arr[j][k]=temp if i==0 else temp/arr[i-1][i-1]
    return arr[-1][-1]


# For F = G,W,D,aD,F_0,F_7, take both F and uF after reduction.
# Row indexes below start at 0. Column order is a^j then u a^j (j=0..3).
data=[clearrow(row) for f in g4 for row in rows(f)]
indices=((0,1,2,3,4,5,6,7),(2,3,4,5,6,7,8,9),(0,1,2,3,4,5,6,10))
two=fmpz_mpoly_ctx.get(("s","t"))
s,t=two.gens()
def minor(idx):
    p=strip(ddet([data[i][:] for i in idx]),allowed)
    assert p.degrees()[0]==0 and p.degrees()[3:]==(0,0,0)
    return two.from_dict({(i,j):val for (_,i,j,*_),val in p.to_dict().items()})

# Cayley transformation. In this function s,t stand for X,Y.
def cay(f):
    X=1-s*s-t*t
    D=1+s*s+t*t-2*s
    ds,dt=f.degrees()
    df=f.to_dict()
    p=two.constant(0)
    xx=[X**i for i in range(ds+1)]
    for k in range(0,f.total_degree()+1):
        h=sum(df.get((k-j,j),0)*xx[k-j]*(2*t)**j for j in range(max(0,k-ds),min(dt,k)+1))
        p=p*D+h
    while not p%D:
        p=p/D
    p=p/p.content()
    return p


def project(f,parity):
    # First use s=X/Y and t=Y^2, removing a factor Y for odd parts.
    p=two.from_dict({(i,(i+j)//2):c for (i,j),c in f.to_dict().items()
                     if (i+j)%2==parity})
    R=s*s+1
    p=strip(p,[t,R,t*R-1,(1+t*R)**2-4*s*s*t])
    # Now t=X^2+Y^2-1, so Y^2=(t+1)/R.
    n=p.degrees()[1]
    d=p.to_dict()
    g=sum(two.from_dict({(i,0):c for (i,k),c in d.items() if k==j})*
          (1+t)**j*R**(n-j) for j in range(n+1))
    return strip(g,[R])

polys=[project(cay(minor(idx)),p) for idx,p in zip(indices,(1,0,0),strict=True)]
assert [f.degrees() for f in polys]==[(23,24),(28,28),(26,28)]
print("Projected degrees in s,t:",[f.degrees() for f in polys])

# Interpolate over Z by forward differences. Account for degree drops
# by the homogeneous resultant and verify two extra evaluations per pair.
from flint import fmpz_poly as Poly
def vector(f):
    n,m=f.degrees()
    d=f.to_dict()
    return [Poly([d.get((i,j),0) for i in range(n+1)]) for j in range(m+1)]
def interpolate(Y,a):
    d=len(Y)-1
    c=[]
    fa=1
    for i in range(d+1):
        r=Y[0]
        q,s=divmod(r,fa)
        assert not s
        c.append(q)
        Y=[v-u for u,v in zip(Y,Y[1:])]
        fa*=i+1
    y=Poly([])
    for i in range(d,-1,-1):
        y=y*Poly([-a-i,1])+c[i]
    return y
def full(f,g):
    F=vector(f)
    G=vector(g)
    n=len(F)-1;m=len(G)-1
    N=int(f.degrees()[0]*m+g.degrees()[0]*n)
    print('Interpolation degree bound:',N)
    def res(k):
        h=Poly([p(k) for p in F]); u=Poly([p(k) for p in G])
        if not h or not u or (h.degree()!=n and u.degree()!=m):return 0
        return h.resultant(u)*h[n]**(m-u.degree())*((-1)**m*u[m])**(n-h.degree())
    a=-(N//2)
    Y=[res(i) for i in range(a,a+N+1)]
    D=interpolate(Y,a)
    assert D(a-3)==res(a-3) and D(a+N+1)==res(a+N+1)
    return D


p0,p1,p2=polys
r1=full(p0,p1)
r2=full(p0,p2)
assert (r1.degree(),r2.degree())==(1009,948)
common=r1.gcd(r2)
x=Poly([0,1])
assert common/common.content()==x**2*(x+1)**5*(x*x+1)**39
print("Resultant degrees 1009 and 948. Primitive gcd s^2 (s+1)^5 (s^2+1)^39.")
# Keep the homogeneous degrees in full(), but test finite roots here.
for c,degrees,expected in [(0,(23,28,27),x+1),(-1,(23,26,26),1)]:
    affine=[Poly([p(c) for p in vector(f)]) for f in polys]
    assert tuple(f.degree() for f in affine)==degrees
    print("Affine t-degrees at s =",c,":",degrees)
    h=reduce(lambda a,b:a.gcd(b),affine)
    assert h/h.content()==expected
print("Specialized primitive gcds t+1 at 0 and 1 at -1. Row 11 excluded.")
