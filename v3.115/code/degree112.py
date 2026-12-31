"""Two cubic sections in GST v3.112. Run with Python 3.10+, SymPy and NumPy."""
import os
for key in ('OPENBLAS_NUM_THREADS', 'MKL_NUM_THREADS', 'OMP_NUM_THREADS'):
    os.environ[key] = '1'
if not __debug__:
    raise RuntimeError('Run without -O or -OO.')
try:
    import resource
    if hasattr(resource,'RLIMIT_AS'):
        soft,hard=resource.getrlimit(resource.RLIMIT_AS)
        resource.setrlimit(resource.RLIMIT_AS,
                           (min(k for k in (soft,hard,27_500_000_000) if k>=0),hard))
except ImportError:
    pass
from itertools import combinations
from math import prod
from sympy import Matrix,Rational
import numpy as np

# Normalized model as in GST v3.111 lifted.py.
from sympy.polys.rings import ring
from sympy import QQ
R,t,a,b,f,h,i,I0,j,l,L0,n,o,r,p=ring('t a b f h i I0 j l L0 n o r p',QQ)
Q=h+i+f-b+2-2*n;P=j+l+f-a+1-2*o;la=h-j-1+n-o
H0=Q*r;J0=P*p-j-1;N0=-r*I0;O0=p*(L0+l+1)-o-1
F0=2*O0-J0-L0-j*l+a*f-a+f+o*(P-2)
A=t-a;B=t-b;G=t;K=t-1
F,H,I,J,L,N,O=(t*t+u*t+v for u,v in ((f,F0),(h,H0),(i,I0),(j,J0),(l,L0),(n,N0),(o,O0)))
def coeff(p,x): return p.coeff_wrt(t,x)
def val(p,x):return p.compose(t,x)
def deg(p):return max(map(sum,p))
U1=J*L+A*F*K-G*O*(2*t+P-2)
U2=H*I+B*F*G-K*N*(2*t+Q)
U3=J*L-A*F*K-I*((j+l-f+a+1)*t+coeff(J*L-A*F*K-I*((j+l-f+a+1)*t),2))
U4=H*I-B*F*G-L*((h+i-f+b)*t+coeff(H*I-B*F*G-L*((h+i-f+b)*t),2))
assert U1.degree(t)<=1 and val(U1,1)==0 and val(U2,0)==0 and U2.degree(t)<=2 and U3.degree(t)<=1 and U4.degree(t)<=1
E=H*K*N-G*J*O-la*I*L
assert E.degree(t)<=3
D=A*I*O-B*L*N
Z=t-l-2*(n-o)-2*a;W=-t+i+2*b+1-2*(n-o)
RJ=J*D-A*B*F*K*N-L*O*F*W
RH=H*D+A*B*F*G*O-I*N*F*Z
assert RJ.degree(t)==RH.degree(t)==5
quads=[coeff(X,k) for X,k in ((U2,2),(E,3),(RJ,5),(RH,5))]
x8,y8=f-a-h-l-n+o,f-b-1-i-j+n-o

k1,k2=2*r*(h-r)-la*l,2*p*(j+2-p)+la*(i+2)
quads.extend((k1,k2))
u,e,v,w,k1,k2=quads
Z0=coeff(H*I-B*F*G-L*((h+i-f+b)*t),2)
S0=coeff(J*L-A*F*K-I*((j+l-f+a+1)*t),2)
S1=S0+j+l-f+a+1
T=la*I0-r*Z0;T1=la*(L0+l+1)+p*S1
d0=val(U4,0);d1=val(U3,1)
X1,X2=Q*r**2-la*L0,P*p**2+la*val(I,1)
Y1=2*(h-r)*L0-r*Q*l
Y2=2*(j+2-p)*val(I,1)-p*P*(i+2)
alpha,beta,c=u-w-I0,v-u-L0,2*e+v+w-u
R0=2*(h-r)*I0-l*Z0
R1=-2*(j+2-p)*(L0+l+1)+(i+2)*S1
E0=[k1,k2,c,e,X1,Y1,X2,Y2,T,d0,R0,T1,d1,R1]
add0=[p*T+r*T1, (i+2)*T+r*R1, -l*T1-p*R0, (i+2)*R0+l*R1]
AA=h-r; BB=j+2-p; ii=i+2
EE=e+r*val(I,1)+p*L0
K1=AA*P*ii;K2=BB*Q*l
ss=S1+2*p*L0;zz=Z0+2*p*L0
RR0=2*AA*I0-l*zz;RR1=-2*BB*val(L,1)+ii*ss
extra=[
(K1+K2)*RR0+2*l*EE*K2,
(K1+K2)*RR1-2*ii*EE*K2,
AA*RR0+l*l*p*r*Q,
AA*RR1-ii*l*p*r*Q,
BB*RR0+2*l*BB*EE-l*r*p*P*ii,
BB*RR1-2*ii*BB*EE+ii*ii*r*p*P,
]

def identities():
    assert U3.degree(t)==U4.degree(t)==1
    assert d1==p*P*val(L,1)-val(I,1)*S1 and d0==r*Q*I0-L0*Z0
    assert r*d0-L0*T==I0*X1 and l*T-r*R0==-I0*k1
    assert p*d1+val(I,1)*T1==val(L,1)*X2 and ii*T1-p*R1==val(L,1)*k2
    assert r*Y1==k1*L0-l*X1 and p*Y2==k2*val(I,1)-ii*X2
    assert all(not g.diff(m) for g in (alpha,beta,c,EE) for m in (I0,L0))
    assert all(deg(g)==2 for g in (u,e,v,w,k1,k2,S1,Z0))
    assert all(deg(g)==3 for g in (X1,X2,Y1,Y2,T,T1,d0,d1,R0,R1))
    # Use the n,b,a slots for lambda,Q,P.
    def replace(g):
        return g.compose(a,a+P-a).compose(b,b+Q-b).compose(n,n+n-la)
    assert tuple(map(replace,(la,Q,P)))==(n,b,a)
    Tbar,Tpbar=replace(T),replace(T1)
    cf=Tbar.diff(f)
    assert (cf-r*(b-a)).diff(a)==(cf-r*(b-a)).diff(b)==cf.diff(f)==0
    assert cf==r*(b-a-3*(h-j-1)+2*n+l-ii)
    assert not Tpbar.diff(f)
    assert Tpbar.compose(p,0)==n*val(L,1)
    assert Z0.compose(b,b+Q-b).compose(n,n+n-la).diff(a).diff(f)==-1
    assert (K1+K2)*p*L0-EE*K2 == (p*P*ii*Y1-r*Q*l*Y2)/2-e*K2
    print('Graph, cubic and auxiliary identities verified.')

rows=E0+add0+extra
sub=[g.compose(I0,-alpha).compose(L0,-beta) for g in rows]
degrees=[2]*3+[3]*5+[4,5,4,4,5,4]+[4]*4+[6]*2+[5]*4
assert list(map(deg,sub))==degrees

# The old univariate t no longer occurs. Use its slot for projective s.
s=t
def hom(g):
    d=deg(g)
    assert not g.diff(t) and not g.diff(I0) and not g.diff(L0)
    return R.from_dict({(d-sum(ex),*ex[1:]):c for ex,c in g.items()})

forms=list(map(hom,sub))
assert all(c==int(c) for g in forms for c in g.values())
x,y=hom(x8),hom(y8)
def cut(mu):
    return [x,y,f+2*h-3*j-4*n-5*o+l-p-4*r-2*s,
            i-mu*h-5*j-2*n+3*o-5*l-2*p+r-3*s]
variables=(s,a,b,f,h,i,j,l,n,o,r,p)
slots=[R.gens.index(var) for var in variables]

def tangent_checks():
    for g in forms+[x-y]:
        # The three-plane through C.
        assert not (g.compose(s,0).compose(h,0).compose(j,0).compose(r,0)
                    .compose(p,0).compose(n,o).compose(i,l).compose(a,b))
    for label,pt,eq,vec,parameters in [
            ('A(50)',[0,-9,-50,1,1,50,1,9,1,1,0,0],forms[3],(64,2401),[1]),
            ('A(51)',[0,-9,-51,1,1,51,1,9,1,1,0,0],forms[3],(16,625),[2]),
            ('C',[0,34,34,35,0,1,0,1,4,4,0,0],forms[0]+forms[1],(1,1),[1,2])]:
        def ev(g):
            return sum(int(c)*prod(v**m[k] for k,v in zip(slots,pt,strict=True))
                       for m,c in g.items())
        def grad(g):
            return [ev(g.diff(q)) for q in variables]
        assert all(ev(g)==0 for g in forms) and pt[4]+pt[8]!=0
        for mu in parameters:
            assert all(ev(g)==0 for g in cut(mu))
        jac=Matrix([grad(g) for g in forms])
        assert jac.rank()==7 and not any(grad(eq))
        basis=Matrix.hstack(*jac.nullspace())
        xy=Matrix([grad(x),grad(y)])*basis
        ds=basis[0,:]
        assert xy.rank()==2 and ds.rank()==1
        line=xy*Matrix.hstack(*ds.nullspace())
        assert line.rank()==1 and line.row_join(Matrix(vec)).rank()==1
        hess=Matrix([[ev(eq.diff(a1).diff(a2)) for a1 in variables] for a2 in variables])
        q=basis.T*hess*basis/2
        k=next(k for k in range(ds.cols) if ds[k])
        multiple=q[k,k]/ds[k]**2
        assert multiple and q==multiple*ds.T*ds
        assert multiple==(1 if label!='C' else -Rational(12*1237**2,1225**3))
        print(label,'rank 7, pencil line',vec,'quadratic scalar',multiple)
    print('Boundary three-plane verified.')

def terms(d,k=7):
    if k==1:
        yield (d,)
        return
    for v in range(d+1):
        for tail in terms(d-v,k-1):
            yield (v,)+tail

def build(mu):
    Hs=[]
    for g,degree in zip(forms,degrees,strict=True):
        lines=cut(mu)
        for var,eq in zip((a,b,f,i),(-x,-y,lines[2],lines[3]),strict=True):
            g=g.compose(var,var-eq)
        assert deg(g)==degree
        Hs.append(g.compose(h,1-n))
    slots7=[R.gens.index(var) for var in (j,r,p,n,o,l,s)]
    cols={m:k for k,m in enumerate(m for d0 in reversed(range(8)) for m in terms(d0))}
    A=np.zeros((5218,len(cols)),dtype=np.float64)
    row=0
    for g,d0 in zip(Hs,degrees,strict=True):
        ts=[]
        for m,coef in g.items():
            mv=tuple(m[k] for k in slots7)
            assert sum(mv)==sum(m)<=d0 and coef==int(coef)
            ts.append((mv,int(coef)%101))
        for degree in range(8-d0):
            for m in terms(degree):
                for k,coef in ts:
                    A[row,cols[tuple(xx+yy for xx,yy in zip(m,k,strict=True))]]=coef
                row+=1
    assert row==len(A) and len(cols)==3432
    return A,cols

# Modular block elimination adapted from GST v3.111 second.py.
def pivots(A):
    A=A.astype(np.int64)
    ids=np.arange(len(A))
    k=0
    cols=[]
    for j in range(A.shape[1]):
        nz=np.flatnonzero(A[k:,j])
        if not len(nz): continue
        t=k+nz[0]
        ids[[k,t]]=ids[[t,k]]
        A[[k,t]]=A[[t,k]]
        A[k]=(A[k]*pow(int(A[k,j]),-1,101))%101
        A[k+1:,j:]=(A[k+1:,j:]-A[k+1:,j,None]*A[k,j:])%101
        k+=1
        cols.append(j)
        if k==len(A): break
    return ids[:k],np.asarray(cols,dtype=int)

def inverse(M):
    n=len(M)
    A=np.hstack((M.astype(np.int64),np.eye(n,dtype=np.int64)))
    for j in range(n):
        t=j+np.flatnonzero(A[j:,j])[0]
        A[[j,t]]=A[[t,j]]
        v=(A[j]*pow(int(A[j,j]),-1,101))%101
        A=(A-A[:,j,None]*v)%101
        A[j]=v
    assert np.array_equal(A[:,:n],np.eye(n))
    return A[:,n:]

def verify(mu):
    A,cols=build(mu)
    # Binary64 in the block updates stores exact integers. Dot products
    # there have <=96 summands of absolute value <=10,000. Other matrix
    # products use int64 and at most 3,432 such summands.
    chosen,rows=[],[]
    start=0
    for j in range(0,A.shape[1],96):
        sel,pc=pivots(A[start:,j:j+96])
        if not len(pc):continue
        pc=pc+j
        chosen.extend(pc)
        selected=A[start+sel]
        T=(inverse(selected[:,pc])@selected)%101
        rows.append((pc,T.astype(np.int64)))
        # Put the selected rows first. All discarded rows are eliminated.
        outside=[start+k for k in sel if k>=len(sel)]
        missing=[start+k for k in range(len(sel)) if k not in sel]
        if missing:A[outside]=A[missing]
        start+=len(pc)
        for k in range(start,len(A),512):
            B=A[k:k+512]
            C=B[:,j:]
            C-=B[:,pc]@T[:,j:]
            np.remainder(C,101,out=C)
    assert start==3208 and not np.any(A[start:])
    chosen=set(chosen)
    free=[m for m,c in cols.items() if c not in chosen]
    assert len(free)==224 and max(map(sum,free))==5
    reductions=np.zeros((len(cols),len(free)),dtype=np.int64)
    reductions[[cols[m] for m in free]]=np.eye(len(free),dtype=np.int64)
    for pc,T in reversed(rows):
        reductions[pc]=(-T@reductions)%101
    mats=[]
    for j in range(7):
        target=[tuple(x+(k==j) for k,x in enumerate(m)) for m in free]
        mats.append(reductions[[cols[m] for m in target]])
    Z=np.vstack([M@N-N@M for M,N in combinations(mats,2)])%101
    dims=[]
    for k in range(3):
        basis=Z[pivots(Z)[0]]
        dims.append(len(basis))
        Z=np.vstack([basis]+[basis@M for M in mats])%101
    assert dims==[131,214,222]
    print('mu',mu,'matrix',A.shape,'rank',start,'free',len(free),'dimensions',*dims,flush=True)

if __name__=='__main__':
    identities()
    tangent_checks()
    for mu in (1,2):
        verify(mu)
    bound=(2*53+11)*16*9
    assert bound==16848
    print('B, 7B/2, 3B, 9B/2, 10B',bound,7*bound//2,3*bound,9*bound//2,10*bound)
