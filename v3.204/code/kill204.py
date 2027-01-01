"""Joint restrictions and transverse classes killed by the H-tail.

The polynomial ring D uses A,H for a=H/M and h=H. The ring R adds y,v.
In cond, y denotes uw at u+w=1. In jet, y tracks the total inner degree,
and v there denotes the variable x in (w,v_actual)=(x,1).
"""
from tail204 import (binary, R, D, a, h, y, v, A, H, pair, parts, determinant)
from math import prod,factorial
from flint import nmod_mat
pol=binary; one=a**0;zero=a*0;det=determinant
def piv(R):
 z,r=R.rref()
 return [next(j for j in range(z.ncols()) if z[i,j]) for i in range(r)]
def clean(f):
 return D.from_dict({(i,d):w for (i,d,z,e),w in f.terms() if z==e==0})
def raw(j):
 return a*pair(j)+v**j if j else h
def cond(s,tail=True):
 P=[(j,p) for j in (range(1,s+1) if tail else [0]) for p in parts(s-j,1)]
 rows=[]
 for j,p in P:
    r={}
    for b in range(2 if tail else 1):
        F=lambda t: prod(h+i for i in range(t+1,s+1))*(pol(t,b)-v*h*(h+t)*pol(t-1,b)) if tail else one
        L=(j-1)*h*F(j-1)*prod(raw(t) for t in p) if j>1 else zero
        for i,k in enumerate(p):
            L+=F(j)*k*raw(k-1)*prod(raw(t) for t in p[:i]+p[i+1:])
        for (i,d,t,l),c in L.terms():
            if not l:r.setdefault((0,b,t),{})[i,d]=c
            if not t:
                u=prod(h+k-1-a for k in range(1,b+1))*h**b if tail else one
                tag=(1,0,l)
                if tag not in r:r[tag]=D.from_dict({})
                r[tag]+=D.from_dict({(i,d):c})*clean(u)
    rows.append(r)
 cols=sorted(set().union(*(set(z) for z in rows)))
 mat=[[D.from_dict(z.get(k,{})) if not k[0] else z.get(k,D.constant(0)) for k in cols] for z in rows]
 return P,cols,mat
def select(mat):
 m=nmod_mat([[int(x(7,109))%1000003 for x in row] for row in mat],1000003)
 return piv(m.transpose()),piv(m)
def minor(mat,r,c):
 try:return det([[mat[i][j] for j in c] for i in r])
 except StopIteration:return A*0
def primitive(vec):
 g=A*0
 for t in vec:
    if t:g=t.gcd(g)
 return [v//g for v in vec]
def flat(f):return R.from_dict({(i,k,0,0):t for (i,k),t in f.terms()})
def data(s,t=True):
 P,C,B=cond(s,t)
 for j in range(len(C)):
    q=primitive([row[j] for row in B])
    for i,z in enumerate(q):B[i][j]=z
 r,c=select(B)
 return P,B,r,c
def getvec(B,r,cols,k):
 Rr=r+[k]
 vec=primitive([(-1)**i*minor(B,Rr[:i]+Rr[i+1:],cols) for i in range(len(Rr))])
 assert all(not sum(a*B[i][l] for a,i in zip(vec,Rr)) for l in range(len(B[0])))
 return dict(zip(Rr,vec))
def jet(P,s,vec,n,tail=True):
 # Multiply by product_{i=2-n}^s(h+i-1-a) divided by rho_{h+s}, times
 # (n!)^2 * (h-a)^n. This also works for h+1-n negative.
 # The first product in g contains consecutive numerators of rho.
 assert tail and n<=s+1
 L=h-a;Y=a*v+1
 Z=zero
 for row,f in vec.items():
    if not f:continue
    j,p=P[row]
    Q=one
    for l in p:Q*=a+y**l*(a*v**l+1)
    if tail:
        U=0
        for l in range(n+1):
            g=prod(h+i-a-1 for i in range(2-n,j-l+1))*prod(h+i for i in range(j-l+1,s+1))
            Co=lambda k:prod(t-a for t in range(k))
            V=Co(l)*v**l-(Co(l-1)*l*v**(l-1) if l else 0)
            U+=y**l*h**j*g*V*(factorial(n)//factorial(l))
        Q*=U
    Z+=flat(f)*Q
 J=zero
 for i in range(n+1):
    w=R.from_dict({(a0,a1,0,b):k for (a0,a1,w,b),k in Z.terms() if w==i})
    b=prod((h if tail else 0)+s-i-j for j in range(n-i))*(factorial(n)//factorial(n-i))
    J+=w*b*Y**(n-i)*L**i
 return J
def coeffs(p,n):
 return [D.from_dict({(r,t):f for (r,t,_,j),f in p.terms() if j==i}) for i in range(n+1)]
def binarybasis(n):
 L=h-a;Y=a*v+1
 e=lambda j:a*(v*L-Y)**j+(L-Y)**j+(L-a-1)*(-Y)**j
 return [coeffs(prod(e(j) for j in p),n) for p in parts(n)]

def phi(J,n):
 cols={5:[0,2,3],7:[0,2,3,4,5]}[n]
 return minor(binarybasis(n)+[coeffs(J,n)],list(range(len(cols))),cols)
def jp(s,f,n):
 return phi(jet(list(f),s,dict(enumerate(f.values())),n),n)
def mul(f,b):
 out={}
 for (j,p),w in f.items():
    for (k,q),z in b.items():
        t=j+k,tuple(sorted(p+q))
        out[t]=out.get(t,0)+w*z
 return out

def nonzero(f):
    assert f
    q, fac=f.factor()
    assert q*prod(g**e for g,e in fac)==f
    for g,e in fac:
        # If g(a,h)=0 then M divides the constant leading
        # coefficient as a polynomial in a. Then test all H.
        m=max(i for (i,j),w in g.terms())
        lead=[(j,int(w)) for (i,j),w in g.terms() if i==m]
        if not m:
            assert g in [H+j for j in range(-1,10)]
            continue
        (j,c),=lead
        assert j==0 and abs(c)<=168
        for M in range(5,abs(c)+1):
            if c%M: continue
            t=sum(w*H**(i+j)*M**(m-i) for (i,j),w in g.terms())
            assert t
            unit,factors=t.factor()
            assert unit*prod(v**l for v,l in factors)==t
            for v,l in factors:
                if v.total_degree()==1:
                    n=-int(v(0,0))
                    d=int(v(0,1)-v(0,0))
                    if n%d==0:
                        h=n//d
                        from math import gcd
                        assert h<4 or gcd(M,h)!=1 or M*h-2*M-3*h<=max(M,h)
    print(q,*(f"({g})^{e}" for g,e in fac))

def witness(s,tail,i):
    P,B,r,cc=data(s,tail)
    z=getvec(B,r,cc,i)
    print("witness",s,tail,"rows",*z,"columns",*cc)
    return {P[j]:v for j,v in z.items()}

def main():
    for s,rank in [(4,4),(5,6)]:
        P,C,B=cond(s)
        r,c=select(B)
        assert len(r)==len(c)==rank
        print("joint",s,"rows",*r,"columns",*c)
        nonzero(minor(B,r,c))
    F=witness(6,True,14)
    G=witness(7,True,15)
    Z=witness(7,False,6)
    for s,L in [(6,F),(7,G)]:
        print("single",s)
        nonzero(jp(s,L,5))
    p2={(0,(2,)):H,(0,(1,1)):-1}
    p3={(0,(3,)):H**2,(0,(1,2)):-3*H,(0,(1,1,1)):2}
    for s in [8,9]:
        f=mul(F,p2 if s==8 else p3)
        g=mul(Z,{(1,()):1} if s==8 else {(2,()):1,(1,(1,)):-1})
        print("double",s)
        nonzero(jp(s,f,5)*jp(s,g,7)-jp(s,f,7)*jp(s,g,5))
    print("Two joint ranks, three null vectors and four transverse tests verified.")

if __name__=="__main__":
    main()
