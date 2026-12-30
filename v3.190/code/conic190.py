"""Check the conic identities and apply the bound to every choice of labels.
With --out DIR, write the two retained tables in DIR instead of comparing.
"""
from pathlib import Path
from runpy import run_path
here=Path(__file__).resolve().parent
run_path(str(here/'limit.py'))
root=here.parent
from argparse import ArgumentParser
from collections import Counter
from hashlib import sha256
from itertools import combinations,permutations
import sympy as s

def identities():
    def det(U,V): return U[0]*V[1]-U[1]*V[0]
    def equal(U,V):
        assert all(s.cancel(x-y)==0 for x,y in zip(U,V,strict=True))
    col=s.Matrix
    x,y=s.symbols('x y')
    L=[col(k) for k in ((x,y),(-y,x),(y,x),(x,-y))]
    a,b,c,d=L
    H=[det(a,b)*det(c,d),det(a,c)*det(b,d),det(a,d)*det(b,c)]
    equal(H,[-(x*x+y*y)**2,-(x*x-y*y)**2,(2*x*y)**2])
    assert s.expand(H[0]-H[1]+H[2])==0
    assert s.Matrix([[s.expand(f).coeff(x,j).coeff(y,4-j) for j in range(5)] for f in H]).rank()==2
    # Verify the column rescaling with common product K of complementary constants.
    e,f,g,K=s.symbols('e f g K')
    cs=[e,f,g,K/g,K/f,K/e]
    sc=[K/(e*f*g),1/e,1/f,1/g]
    for (i,j),c0 in zip(combinations(range(4),2),cs,strict=True):
        assert s.cancel(c0*sc[i]*sc[j]-sc[0])==0
    print("Conic determinants, relation space and column scales OK")

    V=col(s.symbols('v0 v1'))
    W=col(s.symbols('w0 w1'))
    P=s.Symbol('P')
    X=[det(V,m) for m in L]
    Y=[det(W,m) for m in L]
    D=det(W,V)
    for i,j in combinations(range(4),2):
        assert s.expand(Y[i]*X[j]-Y[j]*X[i]-D*det(L[i],L[j]))==0
    for i in range(4):
        equal(X[i]*W-Y[i]*V,-D*L[i])
    A0=s.Symbol('A0')
    DT=P*W
    for i,u in enumerate(L):
        DT+=A0*u*s.prod(X[:i]+X[i+1:])
    assert s.expand(det(DT,V)-P*D+4*A0*s.prod(X))==0
    # The bracket formula at a point of P_ij, and its converse.
    U,Z=col(s.symbols('a0 a1')),col(s.symbols('b0 b1'))
    def R(T,V,U,Z):
        return (det(T,U)*det(V,Z)+det(T,Z)*det(V,U))/det(U,Z)
    T=P*(2*U/det(V,U)+Z/det(V,Z))
    assert s.cancel(det(T,V)+3*P)==0
    assert s.cancel(R(T,V,U,Z)-P)==0
    assert s.cancel(R(T,V,Z,U)+P)==0
    T,S=col((1,0)),col((0,1))
    u,v,r=s.symbols('u v r')
    U,Z=S-u*T,S-v*T
    V=P*(r*T-3*S)
    assert s.cancel(det(V,U)-P*(r-3*u))==0
    assert s.expand(det(T,Z)*(r-3*u)-2*det(U,Z))==r-u-2*v
    P1=s.Symbol('P1')
    h=u+2*v-4*(u+v)
    assert s.expand(h-h.subs({u:v,v:u},simultaneous=True))==v-u
    print("Column lift, matching congruence and degree-one obstruction OK")

    pairs=[((s.I,1),(-s.I,1)),((1,1),(-1,1)),((0,1),(1,0))]
    match=[((0,1),(2,3)),((0,2),(1,3)),((0,3),(1,2))]
    T=col(s.symbols('t0 t1'))
    V=col(s.symbols('v0 v1'))
    squares=0
    for line,groups in zip(pairs,match,strict=True):
        U,Z=map(col,line)
        squares+=R(T,V,U,Z)**2
        for f in (U,Z):
            evaluated=[g.subs({x:f[0],y:f[1]}) for g in L]
            i,j=groups[0]
            k,l=groups[1]
            assert det(evaluated[i],evaluated[j])==det(evaluated[k],evaluated[l])==0
            assert det(evaluated[i],evaluated[k])!=0
            assert det(evaluated[i],f)==0
            assert det(evaluated[k],Z if f==U else U)==0
    assert s.expand(squares-det(T,V)**2)==0
    basis=[s.eye(2),s.diag(1,-1),s.Matrix([[0,1],[1,0]])]
    c=s.symbols('c0:3')
    F=sum((k*h for k,h in zip(c,basis)),s.zeros(2))/6
    assert s.expand(36*F.det()-sum(k**2*h.det() for k,h in zip(c,basis)))==0
    for k,h in zip(c,basis):
        assert s.expand(3*((F+k*h).det()-F.det())-4*k**2*h.det())==0
    print("Six target directions, sum of squares and determinant identities OK")

    t=s.Symbol('t')
    T,S=col((1,t)),col((0,1))
    sums=[sum(det(S,col(q))/det(T,col(q)) for q in line) for line in pairs]
    equal(sums,[2*t/(1+t**2),-2*t/(1-t**2),1/t])
    for i,j in combinations(range(3),2):
        f,g=s.fraction(s.cancel(sums[i]-sums[j]))
        assert s.rem(t**5-t,f,t)==s.rem(t**5-t,g,t)==0
    print("Distinct trace sums away from the six directions OK")
labels='12345'
edges=[''.join(e) for e in combinations(labels,2)]
def edge(i,j): return ''.join(sorted((i,j)))
def excluded(line):
    n,A,E,p,status,res=line.split('\t')
    w=dict(zip(list(labels)+edges,map(int,p),strict=True))
    n,A,E=map(int,(n,A,E))
    assert n>=12 and A==sum(w[i] for i in labels)
    assert 7*n-3*sum(w.values())==6
    r={k:n-sum(t for h,t in w.items() if len(set(h)&set(k))!=1) for k in edges}
    assert min(r.values())>=0 and sum(r.values())==E
    assert list(r.values())==list(map(int,res.split(',')))
    for a,b,c,d,e in permutations(labels):
        if any(t and a not in k for k,t in r.items()):continue
        degrees=[w[edge(i,j)] for i,j in combinations((b,c,d,e),2)]
        deg={w[edge(a,i)]+w[i] for i in (b,c,d,e)}
        assert len(deg)==1
        B,=deg
        H=n-w[a]-2*B
        assert all(degrees[i]+degrees[5-i]==H for i in range(3))
        if H<=0 or H%2:continue
        m=H//2
        if B>A+m:return 4
        if m==1 and not w[a] and degrees==[0,1,1,1,1,2] and n>2*A+2:return 1
        if m==2 and A==2:return 2
        if m==2 and A==3 and w[a]==1 and B==5 and sum(w[i]==1 for i in (b,c,d,e))==2 and all(not d%2 for d in degrees):return 3
    return 0

def tables(folder):
    raw=(root/'data/gap189.tsv').read_bytes()
    assert sha256(raw).hexdigest()=='f11a4695b90b69788eb2303be15da531214ddd5d9dcf25a11a73079529100df1'
    header,*rows=raw.decode('ascii').splitlines()
    assert len(rows)==len(set(rows))==399
    boundary=[a for a in rows if a.split('\t')[2]=='8']
    def pack(data):return ('\n'.join([header]+data)+'\n').encode('ascii')
    assert sha256(pack(boundary)).hexdigest()=='b35ec13aa0bbddcf1a63d45016c81cb68a4316b2eaa15d0418621c2ef072353d'
    assert len(boundary)==52 and rows[185]==boundary[51]
    rejected={i:k for i,a in enumerate(rows,1) if (k:=excluded(a))}
    assert rejected=={1:2,9:2,19:2,186:1,187:3,195:3}
    assert rows[185].split('\t')[3]=='011114444011112'
    for i,k in rejected.items():
        print('gap189 row',i,'case',k,'profile',rows[i-1].split('\t')[3])
    keep=[a for i,a in enumerate(rows,1) if i not in rejected]
    retained=[a for a in keep if a in boundary]
    assert retained==boundary[:-1]
    counter=Counter((int(z[0]),int(z[2])) for z in (a.split() for a in keep))
    assert counter=={(12,8):51,(12,10):56,(12,12):75,(15,10):165,(15,12):46}
    for stem,seq in [('gap190',keep),('boundary190',retained)]:
        name=stem+'.tsv'
        if folder is None:
            assert (root/'results'/name).read_bytes()==pack(seq)
        else:
            folder.mkdir(parents=True,exist_ok=True)
            (folder/name).write_bytes(pack(seq))
        print(name,len(seq),'candidates')

if __name__=='__main__':
    parser=ArgumentParser()
    parser.add_argument('--out',type=Path)
    options=parser.parse_args()
    identities()
    tables(options.out)
