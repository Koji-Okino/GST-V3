"""Reciprocal endpoints. The m,n slots represent M,N following specialization."""
import limit
from math import comb
from flint import fmpz, fmpz_poly, fmpq_poly, nmod_poly
from scale148 import (ctx,u,v,m,p,n,q,r,t,chart,Kbuild,minors,deg,prop,exact,
                      line,Q,multi)
from scale149 import swap,rows
from scale151 import project,taylor,child_totals,reverse
from alternate_scale149 import direct

A,C,E,Delta = u*u-u+1,u*u-u-1,u*u+u-1,u*u+1
B,T = u**3-u**2+1,u**3-u+1
P = u**7+u**6-u**5+2*u**4+u**3-2*u**2+4*u-5
R = 5*u**7-4*u**6+2*u**5-u**4-2*u**3+u**2-u-1
X0,P0,Y0,Q0 = 4*u+(2*u-1)*m,2*u*u+u+Delta*m,4+(2-u)*n,u+2+Delta*n

def specialize(g,d):
    tab = {}
    for (i,j,a,z,b,w,k,l),c in g.terms():
        assert not (z or w or k or l)
        e=(i-j-a+b+d,0,a,0,b,0,0,0)
        tab[e]=tab.get(e,0)+c
    assert min(e[0] for e,c in tab.items() if c)==0
    return ctx.from_dict({e:c for e,c in tab.items() if c})

def reflect(g,d):
    return ctx.from_dict({(d-e[0],0,e[4],0,e[2],0,0,0):c for e,c in g.terms()})

def projections():
    x,a,y,b=chart(u,v,m,n)
    assert [specialize(g,d) for g,d in zip((x,a,y,b),(1,1,0,1))]==[X0,P0,Y0,Q0]
    raw=Kbuild(u,v,m,n)+[exact(g,x*y) for g in minors(u,v,m,n)]
    vals=[specialize(g,d) for g,d in zip(raw,(13,14,17,18,17))]
    assert [deg(g) for g in vals]==[(26,5,5),(28,6,6),(34,7,7),(36,9,9),(34,8,8)]
    for g,s in zip(vals,(-1,-1,-1,1,1)):
        assert reflect(g,deg(g)[0])==s*g
    for f in (A,C,E,Delta,B,T,P,R):
        assert line(f).factor()[1]==[(line(f),1)]
    for f,g in [(C,E),(A,A),(Delta,Delta),(B,T),(P,R)]:
        prop(reflect(f,f.degrees()[0]),g)
    K,L,J,V,W=vals
    # In (16) the two coefficient contents supply a^(6+5).
    a=u-1
    for g in (K,L):
        assert not g%a and (g//a)%a
    assert deg(K)[1]+deg(L)[1]==11
    print("Both K and L have order one at u=1. Resultant content contributes (u-1)^11.",flush=True)
    F=project(K,L)
    ds={deg(g)[0]:g for g,e in F.factor()[1] if deg(g)[2]}
    assert {k:deg(g)[2] for k,g in ds.items()}=={5:2,9:2,14:3,24:5,146:30}
    prop(F,u**11*(u-1)**11*(u+1)*(u-3)*C**5*A**8
         *(ds[5]*ds[14])**2*ds[9]*ds[24]*ds[146])
    G,H=[exact(project(K,g),d) for g,d in [(V,u**12*(u-1)**10),(W,u**14*(u-1)**9)]]
    G,H=[g//g.content() for g in (G,H)]
    assert [deg(g) for g in (G,H)]==[(344,0,75),(305,0,68)]
    print("Reciprocity, five factors and projections (344,75), (305,68).",flush=True)
    return vals,ds,G,H

def small(ds,G,H):
    a,b,j=u-1,u+1,3*u-1
    for i,dr,ds0,target in [
        (5,901,810,u**320*j**4*b**6*E**16*A**24*a**25),
        (9,1201,1082,u**320*Delta**2*C**2*b**4*E**16*A**20),
        (14,1853,1666,u**533*b**2*C**2*A**20*E**24),
        (24,3153,2833,u**567*j**8*(B*T)**8*a**21*A**29),
    ]:
        g,h=[direct(swap(ds[i]),swap(z)) for z in (G,H)]
        z=g.gcd(h)
        assert (g.degree(),h.degree())==(dr,ds0)
        assert z//z.content()==line(target)
        print("Direct",i,dr,ds0,z.degree(),flush=True)

def modular(D,G,H,p=1000000007):
 assert fmpz(p).is_prime()
 def mat(F):return [nmod_poly([int(c)%p for c in g.coeffs()],p) for g in rows(swap(F))]
 A,B,C=map(mat,(D,G,H))
 def degree(F):return len(F)-1
 def weighted(F):return max(g.degree()-j for j,g in enumerate(F))
 def bound(F):return weighted(F)*degree(A)+weighted(A)*degree(F)+degree(A)*degree(F)
 def ev(F,x):
  y=nmod_poly([int(z(x)) for z in F],p)
  assert y.degree()==degree(F)
  return y
 def interp(yy):
  n=len(yy)-1
  fact=[1]
  for i in range(1,n+1):fact.append((i*fact[-1])%p)
  def rec(i,j):
   if j-i==1:
    g=yy[i]*pow(fact[i]*fact[n-i],-1,p)*(-1)**(n-i)%p
    return nmod_poly([g],p),nmod_poly([-9-i,1],p)
   mid=(i+j)//2
   a,b=rec(i,mid);c,d=rec(mid,j)
   return a*d+b*c,b*d
  return rec(0,n+1)[0]
 N,M=bound(B),bound(C)
 assert (N,M)==(19230,17308)
 ys,zs=[],[]
 for j in range(max(N,M)+1):
  x=9+j
  a=ev(A,x)
  if j<=N:ys.append(int(a.resultant(ev(B,x))))
  if j<=M:zs.append(int(a.resultant(ev(C,x))))
 U,V=map(interp,(ys,zs))
 assert (U.degree(),V.degree(),U.gcd(V).degree())==(19085,17174,5299)
 print("Modulo",p,"degrees 19085 17174, gcd 5299.",flush=True)
 return U,V

def horizontal(g):
    a=[fmpz_poly([]) for _ in range(g.degrees()[0]+1)]
    for e,c in g.terms():a[e[0]][e[4]]=c
    return a

def blow(vals,a):
    terms={}
    for i,g in enumerate(vals):
        h=g(fmpz_poly([a,1]))
        for j,c in enumerate(h.coeffs()):
            if c:terms[i+j,j]=c
    d=min(i for i,j in terms)
    out=[fmpz_poly([]) for _ in range(1+max(i for i,j in terms)-d)]
    for (i,j),c in terms.items():out[i-d][j]=c
    return out,d

def zero(D,G,H):
    fs=list(map(horizontal,(D,G,H)))
    totals=[0,0]
    for a,orders in [(-2,(28,74,67)),(-1,(28,63,57)),(2,(12,38,36)),(1,(10,23,21))]:
        fs,actual=zip(*(blow(g,a) for g in fs))
        assert actual==orders
        for i in range(2):totals[i]+=actual[0]*actual[1+i]
    assert totals==[4522,4114]
    # Smooth branch at (u,Z)=(0,3), computed modulo w^12, w=Z-3.
    def value(g,s):
        y=fmpq_poly([])
        for b in g[:12][::-1]:
            y=(y*s+fmpq_poly(b)(fmpq_poly([3,1]))).truncate(12)
        return y
    der=fs[0][1](3)
    assert der and not fs[0][0](3)
    s=fmpq_poly([])
    for j in range(1,12):s[j]=-value(fs[0],s)[j]/der
    assert not value(fs[0],s)
    assert s[2]*25==1 and not s[1]
    for g in fs[1:]:
        y=value(g,s)
        assert not y.truncate(11) and y[11]
    print("At zero",totals,"plus smooth contact 11.",flush=True)
    return min(totals)+11

def infinity(D,G,H):
    # Local Taylor pieces at s=0. Use u for the residue class of z.
    degrees,fs=zip(*(reverse(g) for g in (D,G,H)))
    assert degrees==(116,276,246)
    vals=[horizontal(swap(g)) for g in fs]
    # Formal z-degrees in (18) and actual degrees on the fiber s=0.
    assert [g.degrees()[4] for g in fs]==[30,75,68]
    reduced=[v[0].degree() for v in vals]
    assert reduced==[30,68,57]
    assert abs(vals[0][0][30])==2554416
    print("At s=0 the z-degrees are 30, 68, 57. Absolute leading coefficient of D* is 2554416.",flush=True)
    def jet(val,f):
        ff=line(f)
        layers=[{} for _ in range(24)]
        for i,g in enumerate(val[:24]):
            for j in range(24-i):
                for k,c in enumerate((g%ff).coeffs()):
                    if c:layers[i+j][k,0,0,0,j,0,0,0]=c
                g=g.derivative()//(j+1)
                if not g:break
        d=next(i for i,row in enumerate(layers) if row)
        assert d<=11
        return d,[Q(ctx.from_dict(row)) for row in layers[d:]]
    total=0
    for f,d,h,e in [(u+1,2,10,0),(2*u-3,3,4,0),(3*u*u-9*u+13,5,10,1)]:
        assert line(f).factor()[1]==[(line(f),1)]
        pair=[jet(vals[i],f) for i in (0,2)]
        assert [j for j,b in pair]==[d,h]
        assert child_totals([pair[0],pair[1],pair[1]],f)==[e,e]
        total+=(d*h+e)*f.degrees()[0]
    assert total==134 and 68*116+30*246+30*68-total==17174
    print("At infinity 17308 - 134 = 17174.",flush=True)

def finite(D,G,H):
    assert all(g%u for g in (D,G,H))
    degree=zero(D,G,H)
    fs=[swap(g) for g in (D,G,H)]
    for f,pts,expected in [
        (u-1,[(1,1),None],164),
        (u+1,[(-1,1),(-1,2),(-4,3)],18),
        (Delta,[None],2),(C,[None],12),(E,[None],144),
        (A,[None,(2-3*u,1)],276),
        (B,[(-4*u**2-4*u-8,5)],16),
        (T,[(u**2-2,1)],16),
        (P,[(-4*u**6-12*u**5-20*u**4-48*u**3-100*u**2-192*u-400,195)],2),
        (R,[(5*u**6-4*u**5-3*u**4+3*u**3+u**2-2*u-2,1)],2),
    ]:
        assert all(g%f for g in (D,G,H))
        totals=[0,0]
        for pt in pts:
            if f in (B,T,P,R):
                a,b=pt
                g=Y0 if f in (B,P) else Q0
                assert not (b*g.subs({'y':0})+a*g.derivative(4))%f
                assert g.derivative(4)%f
            root=None if pt is None else (line(pt[0]+u*0),pt[1])
            depth=50 if pt is None or f in (u-1,u+1) else 18
            jets=[taylor(g,line(f),root,depth) for g in fs]
            orders=[j for j,b in jets]
            assert 2*max(orders)<depth
            extra=child_totals(jets,f)
            for i in range(2):totals[i]+=orders[0]*orders[i+1]+extra[i]
        assert min(totals)==expected
        degree+=expected*f.degrees()[0]
        print("Finite",f,totals,flush=True)
    assert degree==5299
    print("Common divisor degree 5299.",flush=True)

def last(vals,ds,G,H):
    for f,p0,a,k in [(u-3,1009,3,0),(E,1009,382,0),(B,1009,200,4),(P,1019,280,2)]:
        assert fmpz(p0).is_prime() and line(f)(a)%p0==0
        def image(g):
            x=nmod_poly([int(c(a)%p0) for c in rows(swap(g))],p0)
            assert x.degree()==(g%f).degrees()[4]
            return x
        g,h=map(image,(G,H))
        assert g.gcd(h).degree()==k
        if k:
            assert Y0.derivative(4)%f
            for poly in (G,H):
                w=poly%f
                for _ in range(k):
                    assert not w.resultant(Y0,4)%f
                    w=w.derivative(4)
        print("Final",f,g.degree(),h.degree(),k,flush=True)
    for i in (9,146):assert multi([Q(g%Delta) for g in (ds[i],G,H)],Q(Delta),4)==1
    z=multi([Q(g%A) for g in (G,H)],Q(A),4)
    assert z==Q(((n-2+3*u)**3*(n-2*u+3)**2)%A)
    assert not Q0.compose(u,v,m,p,2*u-3,q,r,t)%A
    def plug(g):return g.compose(u,v,m,p,2-3*u,q,r,t)%A
    assert multi([Q(plug(g)) for g in vals],Q(A),2)==Q(m+1-3*u)
    assert not (X0-P0).compose(u,v,3*u-1,p,n,q,r,t)%A
    assert not plug(u*Y0-Q0)
    print("Two unit gcds for Delta. At A either q=0 or I=L. Reciprocal endpoints excluded.")

def main():
    vals,ds,G,H=projections()
    small(ds,G,H)
    D=ds[146]
    infinity(D,G,H)
    for p0 in (1000000007,998244353):modular(D,G,H,p0)
    finite(D,G,H)
    last(vals,ds,G,H)

if __name__=="__main__":
    main()
