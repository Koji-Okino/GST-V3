"""Exact rational pencil tests for matching allocations of a fixed quadratic map."""
from pathlib import Path
from runpy import run_path
from itertools import combinations, permutations, product
from collections import Counter
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from flint import fmpq as F, fmpq_poly as Poly

Z=Poly([0,1])
ONE=Poly([1])
I=(F(0),F(1))
E=((1,1,1),(1,-1,-1),(1,-1,1),(1,1,-1))
MATCH=(((0,1),(2,3)), ((0,2),(1,3)), ((0,3),(1,2)))

def add(v,w):
    return v[0]+w[0],v[1]+w[1]
def mul(v,w):
    x,y=v
    u,t=w
    return x*u-y*t,x*t+y*u
def scale(v,f):
    return v[0]*f,v[1]*f
def div(v,w):
    x,y=w
    return scale(mul(v,(x,-y)),1/(x*x+y*y))
def real(v):
    assert not v[1],v
    return v[0]

def K(j,x,y,u,t):
    a,b=mul(x,u),mul(y,t)
    if j==0:
        return mul(I,add(a,b))
    if j==1:
        return add(a,scale(b,-1))
    return add(mul(y,u),mul(x,t))
def residue(j,t,r):
    # Return 2 sigma/K'_j for the direction of label r.
    t2=mul(t,t)
    x=add((F(361),F(0)),scale(t2,-361))
    y=add(scale(t,931),scale(t2,31))
    dx=scale(t,-722)
    dy=add((F(931),F(0)),scale(t,62))
    assert K(j,x,y,x,y)==(0,0)
    a,b=((x,y),(scale(y,-1),x),(y,x),(x,scale(y,-1)))[r]
    if any(b):
        sign=div(K(j,(F(1),F(0)),(F(0),F(0)),a,b),b)
    else:
        sign=div(K(j,(F(0),F(0)),(F(1),F(0)),a,b),scale(a,-1))
    assert not sign[1] and abs(sign[0])==1
    return div(sign,K(j,x,y,dx,dy))

ROOTS=(
    ((F(-19,82),F(-171,82)),(F(19,1601),F(-760,1601)),
     (F(-19,82),F(171,82)),(F(19,1601),F(760,1601))),
    tuple((v,F(0)) for v in (F(-19,7),F(19,56),F(-19,55),F(19,6))),
    tuple((v,F(0)) for v in (F(-1),F(1),F(-931,31),F(0)))
)
ALL=frozenset(range(4))
def options(j,d):
    # Roots 0 and 2, then 1 and 3, are conjugates in matching 0.
    for s in combinations(range(4),d):
        if j==0 and any((u+2)%4 not in s for u in s):
            continue
        yield frozenset(s)
def nonsplit(s):return s in ({0,1},{2,3})
def block(j,s,r):
    # Partial fraction expansion for all three basis monomials of Q.
    den=(ONE, Poly())
    num=[(Poly(),Poly()) for _ in range(3)]
    for ix in sorted(s):
        t=ROOTS[j][ix]
        lin=Z-t[0],Poly([-t[1]])
        f=residue(j,t,r)
        for p in range(3):
            num[p]=add(mul(num[p],lin),mul(den,f))
            f=mul(f,t)
        den=mul(den,lin)
    return real(den),tuple(map(real,num))
def verify_roots():
    roots=[z for group in ROOTS for z in group]
    assert all(x!=y for x,y in combinations(roots,2))
    for j,(pairs,group) in enumerate(zip(MATCH,ROOTS)):
        for z in group:
            a,b=pairs[0]
            c,d=pairs[1]
            assert residue(j,z,a)==residue(j,z,b)
            assert residue(j,z,c)==residue(j,z,d)==scale(residue(j,z,a),-1)
        targets=(((F(0),F(1)),(F(0),F(-1))),
                 ((F(1),F(0)),(F(-1),F(0))),
                 ((F(0),F(0)),None))
        for index,t in enumerate(group):
            x=add((F(361),F(0)),scale(mul(t,t),-361))
            y=add(scale(t,931),scale(mul(t,t),31))
            target=targets[j][index//2]
            if target is None:
                assert not any(y) and any(x)
            else:
                assert any(y) and x==mul(target,y)
verify_roots()
BLOCK={(j,s,r):block(j,s,r) for j in range(3) for d in range(5)
       for s in options(j,d) for r in range(4)}

def combine(j,k,u,v,r,x,y):
    # Numerator of the row supported on coordinates j,k with weights x,y.
    a,p=BLOCK[j,u,r]
    b,q=BLOCK[k,v,r]
    return tuple(x*b*f+y*a*g for f,g in zip(p,q))

def divide(num,den):
    q,r=divmod(num,den)
    assert not r
    return q

def pair(num,basis):
    return tuple(sum((w[j]*num[j] for j in range(3)), start=Poly()) for w in basis)

def incidence(A,N):
    return N[1]*A[0]-N[0]*A[1]

def maps(N,F0,U,C,r):
    # t=(N_1:-N_0) is the unique parameter selected by the root.
    T=N[1],-N[0]
    H=divide(incidence(F0,N),U)
    m=C.degree()+U.degree()-1
    L=sum(t*f[m] for t,f in zip(T,F0))
    B=Z*H-L*C,H
    assert max(f.degree() for f in B)<=r
    return T,B

def subst(f,d,B):
    u,v=B
    return sum((f[j]*u**j*v**(d-j) for j in range(d+1)),start=Poly())
def test(i,h,j,k,l,C0,U0,V0):
    e,f=E[i],E[h]
    C=BLOCK[j,C0,i][0]
    U=BLOCK[k,U0,i][0]
    V=BLOCK[l,V0,i][0]
    W=BLOCK[k,ALL-U0,h][0]
    X=BLOCK[l,ALL-V0,h][0]
    J=U*V
    JH=W*X
    d=J.degree()
    c=C.degree()
    # First projection with the same row at i and h.
    ni=combine(k,l,U0,V0,i,e[k],-e[l])
    nh=combine(k,l,ALL-U0,ALL-V0,h,e[k],-e[l])
    # Restrict Q to the common kernel of the leading coefficient.
    coeff=[n[d-1] for n in ni]
    assert coeff==[n[7-d] for n in nh]
    pivot=next(jj for jj in range(3) if coeff[jj])
    basis=[]
    for jj in range(3):
        if jj!=pivot:
            b=[F(0)]*3
            b[jj]=F(1)
            b[pivot]=-coeff[jj]/coeff[pivot]
            basis.append(b)
    Q=tuple(Poly(v) for v in basis)
    N=pair(ni,basis)
    M=pair(nh,basis)
    assert all(n.degree()<=d-2 for n in N)
    assert all(n.degree()<=6-d for n in M)
    det=divide(incidence(Q,N),J)
    if det==0:
        assert d==3
        return "degenerate"
    assert det.degree()==0 and divide(incidence(Q,M),JH)==det
    # Second projections give the forward and reverse maps.
    Fi=pair(combine(j,k,C0,U0,i,e[j],-e[k]),basis)
    Fh=pair(combine(j,k,C0,ALL-U0,h,f[j],-f[k]),basis)
    r=c+d-3
    s=c+5-d
    T,B=maps(N,Fi,U,C,r)
    _,A=maps(M,Fh,W,C,s)
    assert B[1] and A[1]
    # Evaluate the two incidence conditions, each divided by C.
    g=divide(sum(t*subst(m,6-d,B) for t,m in zip(T,M)),C)
    gdegree=d-2+r*(6-d)-c
    w=divide(subst(A[0],s,B)-Z*subst(A[1],s,B),C)
    wdegree=r*s+1-c
    assert g.degree()<=gdegree and w.degree()<=wdegree
    # At least one test does not vanish at a = infinity.
    assert g.degree()==gdegree or w.degree()==wdegree
    both=g.gcd(w)
    if both.degree()==0:
        return "coprime"
    # Leading coefficients in the two second projections give
    # nonzero scalar multiples of mu and lambda on this pencil.
    Li=sum(t*f[c+U.degree()-1] for t,f in zip(T,Fi))
    Lh=sum(t*f[c+W.degree()-1] for t,f in zip(T,Fh))
    assert both.degree()==4 and Li*Lh and not (Li*Lh)%both
    return "forbidden quartic"

def cases():
    # The shorter separating factor belongs to k when d=3.
    for i,h in permutations(range(4),2):
        j=next(j for j in range(3) if tuple(sorted([i,h])) in MATCH[j])
        other=[u for u in range(3) if u!=j]
        for row,c,d in [(3,3,4),(5,2,3),(8,2,4),(11,1,3),(13,1,4),(16,0,4)]:
            for k,l in (permutations(other) if d==3 else [other]):
                for C,U,V in product(options(j,c),options(k,d-2),options(l,2)):
                    if sum(nonsplit(s) for s in (C,U,V))<=1:
                        yield row,(i,h,j,k,l,C,U,V)

def check():
    counts=Counter()
    for row,args in cases():
        outcome=test(*args)
        if row in (5,11):
            assert (outcome=="degenerate")==nonsplit(args[-1])
        counts[row,outcome]+=1
    expected={3:(0,384,0),5:(128,640,0),8:(0,744,24),
              11:(0,256,0),13:(0,384,0),16:(0,224,0)}
    print("Row   degenerate   coprime   forbidden quartic   total")
    for row,values in expected.items():
        found=tuple(counts[row,key] for key in ("degenerate","coprime","forbidden quartic"))
        assert found==values
        print(row,*found,sum(found))
    assert sum(counts.values())==2784
    print("All 2784 ordered real allocations excluded for the fixed map.")

if __name__=="__main__":
    check()
