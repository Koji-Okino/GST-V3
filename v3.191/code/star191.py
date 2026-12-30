"""Exact tests for interpolation and the degree-two fiber obstruction."""
from pathlib import Path
from runpy import run_path
from itertools import combinations,product
from hashlib import sha256
here=Path(__file__).resolve().parent
if (here/'limit.py').exists():
    run_path(str(here/'limit.py'))
import sympy as s

def det(a,b):
    return a[0]*b[1]-a[1]*b[0]
def columns(x,y):
    return [s.Matrix(z) for z in ((x,y),(-y,x),(y,x),(x,-y))]
def polar(a,b):
    return [s.I*a.dot(b),a[0]*b[0]-a[1]*b[1],a[0]*b[1]+a[1]*b[0]]
def identities():
    A,B,C,D=s.symbols('A B C D')
    V,T=map(s.Matrix,((A,B),(C,D)))
    E=s.eye(2)
    f,p,c,X=s.symbols('f p c X')
    assert s.expand(det(s.Matrix((f,3*p)),s.Matrix((c,3*X)))-3*(X*f-c*p))==0
    R=polar(V,T)
    assert s.expand(sum(a*a for a in R)-det(V,T)**2)==0
    K=polar(V,V)
    assert s.expand(sum(a*a for a in K))==0
    for L in columns(A,B):
        assert all(s.expand(a*a-b*b)==0 for a,b in zip(K,polar(L,L)))
    for j,(u,z) in enumerate([((1,s.I),(1,-s.I)),((1,1),(1,-1)),((1,0),(0,1))]):
        u,z=map(s.Matrix,(u,z))
        W=2*u*det(V,z)+z*det(V,u)
        assert s.expand(det(V,W)-3*det(V,u)*det(V,z))==0
        assert s.cancel(polar(V,W)[j]/det(V,u)/det(V,z)) in (1,-1)
    M=V*T.T
    J=s.diag(1,-1)
    def extract(M):
        return [s.I*M.trace(),M[0,0]-M[1,1],M[0,1]+M[1,0],M[0,1]-M[1,0]]
    for j,N in enumerate((-M.adjugate(),J*M.adjugate()*J,J*M.T*J)):
        assert all(s.expand(a-(-b if i==j else b))==0 for i,(a,b) in enumerate(zip(extract(N),extract(M))))
    print('Polarizations, local directions and three matrix reflections OK')

def example():
    t=s.Symbol('t')
    V=s.Matrix((5-3*t,7*t-3))
    L=columns(t*t,2)
    X=[det(V,l).expand() for l in L]
    assert len([z for z in X if s.degree(z,t)==3])==4
    assert all(s.gcd(a,b)==1 for a,b in combinations(X,2))
    H=[t*t+2*t+2,t*t-2,t*t,1,t*t+2,t*t-2*t+2]
    assert all(s.expand(H[j]*H[5-j]-k)==0 for j,k in enumerate((t**4+4,t**4-4,t**2)))
    assert all(s.gcd(h,x)==1 for h in H for x in X)
    r=s.symbols('r0:8')
    T=s.Matrix([sum(r[k+j]*t**j for j in range(4)) for k in (0,4)])
    rows=[]
    for (i,j),h in zip(combinations(range(4),2),H):
        k=min(set(range(4))-{i,j})
        v=2*X[k]*L[i]+X[i]*L[k]
        a=det(T,v).expand()
        if h==1:  # the double point at infinity, in total degree eight
            rows.extend(a.coeff(t,d) for d in [8,7])
        else:
            b=s.rem(a,h,t)
            rows.extend(b.coeff(t,d) for d in range(2))
    for i,w in enumerate([1,3]):
        assert X[i].subs(t,w)==0 and V[0].subs(t,w)!=0
        v=3*V[0]*L[i]-2*L[i][0]*V
        b=s.rem(det(T,v),(t-w)**2,t)
        rows.extend(b.coeff(t,d) for d in range(2))
    M=s.Matrix(rows).jacobian(r)
    assert M.shape==(16,8) and M.rank()==8
    print('Rational example 16 by 8, rank 8, including two double fibers')

def scan():
    raw=(here.parent/'data'/'boundary190.tsv').read_bytes()
    assert sha256(raw).hexdigest()=='bbc0a011d95f094f367e882eebf5c6ca2202141d351694f59b1dd4f8ba35b470'
    head,*rows=raw.decode('ascii').splitlines()
    assert len(rows)==51
    I=set(range(5))
    edges=[frozenset(p) for p in combinations(sorted(I),2)]
    stars={}
    for z,row in enumerate(rows,1):
        n,A,E,code,status,res=row.split()
        u=list(map(int,code[:5]))
        p=dict(zip(edges,map(int,code[5:]),strict=True))
        assert (int(n),int(A),int(E),sum(u),sum(p.values()))==(12,4,8,4,22)
        r=[12-sum(u[c] for c in I-e)-p[e]-sum(p[frozenset(k)] for k in combinations(I-e,2)) for e in edges]
        assert r==list(map(int,res.split(','))) and min(r)>=0 and sum(r)==8
        for a in I.intersection(*(e for e,t in zip(edges,r) if t)):
            S=I-{a}
            assert u[a]==2 and sorted(u[i] for i in S)==[0,0,1,1]
            assert {u[i]+p[frozenset([a,i])] for i in S}=={3}
            pairs=[(p[e],p[frozenset(S-e)]) for e in edges if a not in e and min(S) in e]
            assert len(pairs)==3 and all(j+k==4 for j,k in pairs)
            deg=sorted(min(j,k) for j,k in pairs)
            admissible=[]
            for dist in product(range(3),repeat=3):
                # dist[j] is the multiplicity of the smaller factor in fiber one.
                occ=[(h,d-h) for d,h in zip(deg,dist)]
                if any(b<0 for a,b in occ):continue
                if occ.count((2,0))+occ.count((0,2))>1:continue
                if not any(b==a for a,b in occ):continue  # conjugate target roots
                admissible.append(sum((a==1)+(b==1) for a,b in occ))
            assert z not in stars
            stars[z]=min(admissible)
            print('Row',z,code,'matching minima',*deg,'split lower bound',stars[z])
    assert stars=={3:3,5:3,8:4,11:4,13:3,16:2}
    print('Six residual stars among 51 profiles. No existence inference.')
if __name__=='__main__':
    identities()
    example()
    scan()
