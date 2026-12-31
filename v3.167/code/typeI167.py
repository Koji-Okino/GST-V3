"""Row I. Check universal square relations, a determinant and ten obstructions."""
import limit, json, math
from pathlib import Path
from flint import fmpz_poly as Poly
data=json.loads((Path(__file__).resolve().parents[1]/"results/quartics167.json").read_text())
import flint as f
import time
from math import prod
ct=f.fmpz_mpoly_ctx.get(('x','a','b','t'));x,a,b,t=ct.gens()
# P2=0 Q2=infty; P3=1 Q3=x, P4=a Q4=b
def N():
 D=t*(t-1)*(t-x)*(t-a)*(t-b)
 U=-27*(D//t);V=-27*(D//(t-1))+(D//(t-x));W=-27*(D//(t-a))+(D//(t-b))
 X=U-V;Y=U-W
 assert not (X*Y*(Y-X))%D
 return 3*(X*Y.derivative(3)-Y*X.derivative(3))+2*(X*Y*(Y-X)//D)
def coeffs(F):
 J=[0*x for i in range(F.degrees()[3]+1)]
 for key,z in F.to_dict().items():
  i,j,k,d=key
  J[d]+=int(z)*x**i*a**j*b**k
 return J[::-1]
N0=N()
def interp(vals,a):
 k=len(vals)-1
 v=vals[:]
 r=[]
 for i in range(k+1):
  y,rem=divmod(v[0],math.factorial(i));assert not rem
  r.append(y); v=[j-i for i,j in zip(v,v[1:])]
 t=Poly([0,1]);out=Poly([])
 for i in range(k,-1,-1):out=out*(t-a-i)+r[i]
 return out
c=coeffs(N0)
assert len(c)==7 and all(not v.subs({'a':1}).compose(x,a,x,t) for v in c)
I,J,K,L=ct.gens()
P=[I*I,2*I*J,2*I*K+J*J,2*I*L+2*J*K,2*J*L+K*K,2*K*L,L*L]
rows=[]
for rel in data['relations']:
    assert all(len(idx)==4 and all(0<=k<=6 for k in idx) for _,idx in rel)
    def evalrel(v):
        return sum(m*prod(v[k] for k in idx)for m,idx in rel)
    assert not evalrel(P)
    g=evalrel(c).primitive()[1]
    assert g
    while not g%a:
        g=g//a
    rows.extend([g,g*a,g*b])
assert len(rows)==135
sp=sorted({(j,k) for g in rows for i,j,k,l in g.to_dict() if j+k>=4})
assert len(sp)==86
M=[]
for g in rows:
    assert g.degrees()[0]<=8 and g.degrees()[3]==0
    d=g.to_dict()
    M.append([Poly([d.get((i,j,k,0),0)for i in range(9)])for j,k in sp])
assert all((i,j) in sp for i in range(6)for j in range(2)if i+j>=4)
print('Verified 45 relations on the universal cubic square. Matrix',len(M),len(sp))
def compute():
    A=[M[i]for i in data['rows']]
    assert len(A)==86
    d=sum(max(p.degree()for p in row)for row in A)
    d=min(d,sum(max(p.degree() for p in row)for row in zip(*A)))
    assert d==595
    def det(v):
        return f.fmpz_mat([[p(v) for p in row]for row in A]).det()
    a=-(d//2)
    R=interp([det(i)for i in range(a,a+d+1)],a)
    assert R.degree()==380
    print('Interpolation bound',d,'determinant degree',R.degree())
    z=Poly([0,1])
    R=R//R.content()
    for h,m in [(z,47),(z-1,84)]:
        R,r=divmod(R,h**m)
        assert not r and R%h
    assert R.degree()==249
    return R
H=compute()
J=H.gcd(H.derivative())
J=J//J.gcd(J.derivative())
assert J.degree()==43
print('Orders at 0,1: 47,84. Remaining degree',H.degree(),'distinct repeated roots',J.degree())
def red(h,p):
    return f.nmod_poly([int(c)%p for c in h],p)
tests=[(4001,1099),(4001,3349),(4001,2843),(4001,1768),(4001,2440),
       (4001,470),(4003,1789),(4003,3813),(4001,2300),(4003,3783)]
def test(p,x0):
    assert f.fmpz(p).is_prime()
    w=f.nmod_mat([[int(r(x0))%p for r in row]for row in M],p)
    K,d=w.nullspace()
    if d==0:
        return d,'full'
    assert d in (2,4)
    def vec(i,j):
        return [sum((-1)**(4-l)*math.comb(4,l)*K[sp.index((i+l,j)),k]
                    for l in range(5)if i+l+j>=4) for k in range(d)]
    keys=[(i,j)for i in range(2,5)for j in range(9)]
    def batch(u,v):
        return f.nmod_mat([vec(i+u,j+v)for i,j in keys],p)
    C,A,B=batch(0,0),batch(1,0),batch(0,1)
    def project(T):
        h,r=T.transpose().rref()
        assert r==d
        ids=[next(j for j in range(len(keys))if h[i,j]) for i in range(d)]
        def sub(Y):
            return f.nmod_mat([Y.tolist()[i]for i in ids],p)
        return sub(T).inv(),sub
    R,sub=project(B)
    ch=(R*sub(A)).charpoly()
    if ch.gcd(f.nmod_poly([int(c)%p for c in reversed(J.coeffs())],p)).degree()==0:
        return d,'ratio'
    assert d==2
    T=R*sub(A)
    unit=f.nmod_mat([[1,0],[0,1]],p)
    U=0*unit
    for c in J.coeffs():
        U=U*T+(int(c)%p)*unit
    if U!=unit*0:
        return d,"matrix"
    R,sub=project(C)
    L,Mb=R*sub(A),R*sub(B)
    def tr(Q):
        return Q[0,0]+Q[1,1]
    # The last two rows are traced with weights 1 and the residual coordinate.
    assert L*Mb==Mb*L
    q=f.nmod(x0,p)
    delta=Mb-unit*q
    T=delta.inv()+(2*Mb-tr(Mb)*unit).inv()+27*(Mb-L).inv()
    t=27/(q-1)-tr(delta.inv())
    rows=[[1,30,0,q+tr(Mb)], [1,t*q,t,t*q*q-30*q]]
    for H in [unit,Mb]:
        rows.append([tr(H*G)for G in (unit,T*Mb,T,T*Mb*Mb-30*Mb)])
    C=f.nmod_mat(rows,p)
    assert C.det()
    return d,'nodes '+str(C.det())
factors=J.factor()[1]
assert len(factors)==len(tests)
seen=set()
for p,x0 in tests:
    i,=[i for i,(h,e) in enumerate(factors) if not red(h,p)(x0)]
    assert i not in seen
    seen.add(i)
    print(factors[i][0].degree(),p,x0,*test(p,x0))
print('All irreducible factors excluded.')
