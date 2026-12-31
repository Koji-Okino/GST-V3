"""Negative reciprocal endpoints. Variables m,n store M,N after specialization.
No serialized polynomial or precomputed factor file is used.
"""
import limit
from flint import fmpz, fmpq_poly, nmod_poly
from scale148 import (ctx,u,v,m,p,n,q,r,t,chart,Kbuild,minors,deg,prop,exact,
                      line,Q,multi,get)
from scale149 import swap,rows
from scale151 import project,taylor,child_totals,reverse
from alternate_scale149 import direct
from scale152 import specialize,horizontal,blow

A,U,C,E,Delta = u*u-u+1,u*u+u+1,u*u-u-1,u*u+u-1,u*u+1
B,T = u**3+u**2-1,u**3-u+1
P = u**7-u**6-u**5-2*u**4+u**3+2*u**2+4*u+5
R = 5*u**7-4*u**6+2*u**5-u**4-2*u**3+u**2-u-1
X0,P0,Y0,Q0 = 4*u+(2*u-1)*m,2*u*u+u+Delta*m,4-(2+u)*n,u-2+Delta*n


def reflect(g,d):
    # u^d g(-1/u, -N, -M)
    return ctx.from_dict({(d-e[0],0,e[4],0,e[2],0,0,0):
                          (-1)**(e[0]+e[2]+e[4])*c for e,c in g.terms()})


def projections():
    x,a,y,b=chart(u,-v,m,n)
    assert [specialize(g,d) for g,d in zip((x,a,y,b),(1,1,0,1))]==[X0,P0,Y0,Q0]
    assert -reflect(X0,1)==Y0 and -reflect(P0,2)==Q0
    raw=Kbuild(u,-v,m,n)+[exact(g,x*y) for g in minors(u,-v,m,n)]
    vals=[specialize(g,d) for g,d in zip(raw,(13,14,17,18,17))]
    assert [deg(g) for g in vals]==[(26,5,5),(28,6,6),(34,7,7),(36,9,9),(34,8,8)]
    for g,s in zip(vals,(1,-1,1,1,-1)):
        assert reflect(g,deg(g)[0])==s*g
    for f in (A,U,C,E,Delta,B,T,P,R):
        assert line(f).factor()[1]==[(line(f),1)]
    for f,g in [(C,C),(E,E),(A,U),(Delta,Delta),(B,T),(P,R),(u-3,3*u+1)]:
        prop(reflect(f,f.degrees()[0]),g)
    K,L,J,V,W=vals
    assert K.gcd(L)==1
    print("Coprime K and L in the integral polynomial ring.",flush=True)
    F=project(K,L)
    ds={deg(g)[0]:g for g,e in F.factor()[1] if deg(g)[2]}
    assert {k:deg(g)[2] for k,g in ds.items()}=={5:2,10:2,14:3,24:5,152:30}
    prop(F,u**11*(u-1)*(u+1)**2*(u-3)*Delta*A**5*C**8
         *(ds[5]*ds[14])**2*ds[10]*ds[24]*ds[152])
    G,H=[exact(project(K,g),d) for g,d in [(V,u**12),(W,u**14)]]
    assert G.content()==H.content()==12500000
    G,H=[g//g.content() for g in (G,H)]
    assert all(g.content()==1 for g in (*ds.values(),G,H))
    assert [deg(g) for g in (G,H)]==[(354,0,75),(314,0,68)]
    print("Negative reciprocal exchange, five factors and projections (354,75), (314,68).",flush=True)
    return vals,ds,G,H


def small(ds,G,H):
    a,b,j=u-1,u+1,3*u+1
    for i,dr,ds0,target in [
        (5,921,828,u**320*j**4*b**5*U**16*a**21*C**26),
        (10,1296,1168,u**320*Delta**2*A**2*E**3*b**7*U**16*C**20*a**21),
        (14,1883,1693,u**533*b**2*A**2*E**3*a**9*U**24*C**28),
        (24,3203,2878,u**567*b**8*j**8*(B*T)**8*E**9*a**18*C**28),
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
 assert (N,M)==(19980,17986)
 ys,zs=[],[]
 for j in range(max(N,M)+1):
  x=9+j
  a=ev(A,x)
  if j<=N:ys.append(int(a.resultant(ev(B,x))))
  if j<=M:zs.append(int(a.resultant(ev(C,x))))
 U,V=map(interp,(ys,zs))
 assert (U.degree(),V.degree(),U.gcd(V).degree())==(19835,17852,5423)
 # Both points are outside both interpolation grids.
 for x in (19990,19991):
  a=ev(A,x)
  assert U(x)==a.resultant(ev(B,x)) and V(x)==a.resultant(ev(C,x))
 print("Modulo",p,"degrees 19835 17852, gcd 5423. Extra nodes 19990, 19991 verified.",flush=True)
 return U,V

def infinity(D,G,H,prior=False):
    # u=1/s, N=s z. Slot 0 is the residue class of a root in z.
    degrees,fs=zip(*(reverse(g) for g in (D,G,H)))
    assert degrees==((116,276,246) if prior else (122,286,255))
    vals=[horizontal(swap(g)) for g in fs]
    assert vals[0][0].degree()==30 and abs(vals[0][0][30])==2554416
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
    totals=[0,0]
    for f,orders,extra in [(u+1,[2,11,10],[0,0]),(2*u-3,[3,3,4],[0,0]),
                           (3*u*u-9*u+13,[5,11,10],[2,1])]:
        assert line(f).factor()[1]==[(line(f),1)]
        jets=[jet(val,f) for val in vals]
        assert [j for j,b in jets]==orders
        assert child_totals(jets,f)==extra
        for i in range(2):
            totals[i]+=(orders[0]*orders[i+1]+extra[i])*f.degrees()[0]
    assert totals==[145,134]
    bounds=[d*degrees[0]+30*degrees[i+1]+30*d for i,d in enumerate((75,68))]
    assert bounds==([19230,17308] if prior else [19980,17986])
    reduced=[a-b for a,b in zip(bounds,totals)]
    assert reduced==([19085,17174] if prior else [19835,17852])
    print("At infinity",bounds,"minus",totals,"gives",reduced,flush=True)

def zero(D,G,H):
    fs=list(map(horizontal,(D,G,H)))
    totals=[0,0]
    for a,orders in [(2,(28,74,67)),(-1,(28,63,57)),(-2,(12,38,36)),(1,(10,23,21))]:
        fs,actual=zip(*(blow(g,a) for g in fs))
        assert actual==orders
        for i in range(2):totals[i]+=actual[0]*actual[1+i]
    assert totals==[4522,4114]
    # Smooth branch at (u,Z)=(0,-3), computed modulo w^12, w=Z+3.
    def value(g,s):
        y=fmpq_poly([])
        for b in g[:12][::-1]:
            y=(y*s+fmpq_poly(b)(fmpq_poly([-3,1]))).truncate(12)
        return y
    der=fs[0][1](-3)
    assert der and not fs[0][0](-3)
    s=fmpq_poly([])
    for j in range(1,12):s[j]=-value(fs[0],s)[j]/der
    assert not value(fs[0],s)
    assert s[2]*25==-1 and not s[1]
    for g in fs[1:]:
        y=value(g,s)
        assert not y.truncate(11) and y[11]
    print("At zero",totals,"plus smooth contact 11.",flush=True)
    return min(totals)+11

def finite(D,G,H):
    assert all(g%u for g in (D,G,H))
    degree=zero(D,G,H)
    fs=[swap(g) for g in (D,G,H)]
    for f,pts,expected in [
        (u-1,[(4,3),(1,2)],[154,136]),
        (u+1,[(3,2),(4,1),None],[35,26]),
        (Delta,[(4-7*u,5)],[2,2]),(A,[None],[15,12]),(U,[None],[157,144]),
        (C,[None,(8-u,5)],[369,324]),(E,[(3*u+2,3)],[24,24]),
        (B,[(4*u**2-4*u+8,5)],[24,16]),
        (T,[(-3*u**2-4*u+6,5)],[24,16]),
        (P,[(4*u**6-12*u**5+20*u**4-48*u**3+100*u**2-192*u+400,195)],[3,2]),
        (R,[(-15*u**6-8*u**5+25*u**4+3*u**3-15*u**2+2*u+14,5)],[3,2]),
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
            depth=50 if pt is None or f in (u-1,u+1) else 22
            jets=[taylor(g,line(f),root,depth) for g in fs]
            orders=[j for j,b in jets]
            assert 2*max(orders)<depth
            extra=child_totals(jets,f)
            for i in range(2):totals[i]+=orders[0]*orders[i+1]+extra[i]
        assert totals==expected
        degree+=min(totals)*f.degrees()[0]
        print("Finite",f,totals,flush=True)
    assert degree==5423
    print("Common divisor degree 5423.",flush=True)

def last(vals,G,H):
    for f,p0,a,d1,d2,k in [(u-3,1009,3,75,68,0),(U,1009,374,62,56,0),
                            (B,1009,809,75,68,4),(P,1019,739,75,68,2),
                            (E,1009,382,75,68,3)]:
        assert fmpz(p0).is_prime() and line(f)(a)%p0==0
        def image(g):
            x=nmod_poly([int(c(a)%p0) for c in rows(swap(g))],p0)
            assert x.degree()==(g%f).degrees()[4]
            return x
        g,h=map(image,(G,H))
        assert (g.degree(),h.degree(),g.gcd(h).degree())==(d1,d2,k)
        if k:
            L=3*n-3*u-2 if f==E else Y0
            assert L.derivative(4)%f
            orders=(6,4) if f==B else (3,2) if f==P else (3,3)
            assert min(orders)==k
            for poly,order in zip((G,H),orders,strict=True):
                w=poly%f
                for _ in range(order):
                    assert not w.resultant(L,4)%f
                    w=w.derivative(4)
                assert w.resultant(L,4)%f
            print("Exact orders in G and H:",orders,flush=True)
        print("Final",f,d1,d2,k,flush=True)

    def plug(g):
        d=g.degrees()[4]
        return sum(get(g,4,i)*(3*u+2)**i*3**(d-i) for i in range(d+1))%E
    assert multi([Q(plug(g)) for g in vals],Q(E),2)==Q(m-u)-Q(1+u*0)/3
    xdif=X0-P0
    assert not sum(get(xdif,2,i)*(3*u+1)**i*3**(1-i) for i in range(2))%E
    assert not plug(u*Y0-Q0)
    print("At E, x=p and y=q.",flush=True)

    # Specialize first. These three resultants have a common finite
    # root N at any solution. Their reductions already generate (1).
    K,L,J,V,W=[g%C for g in vals]
    assert [deg(g)[1:] for g in (K,J,W,V)]==[(3,3),(5,5),(8,8),(9,9)]
    assert fmpz(1009).is_prime() and line(C)(383)%1009==0
    current=None
    for g,d0 in [(K,44),(J,80),(W,120)]:
        R0=g.resultant(V,2)%C
        image0=nmod_poly([int(c(383)%1009) for c in rows(swap(R0))],1009)
        assert deg(R0)[2]==image0.degree()==d0
        current=image0 if current is None else current.gcd(image0)
    assert current.degree()==0
    print("At C, specialized degrees 44 80 120, unit gcd. Negative reciprocal endpoints excluded.")


def main():
    vals,ds,G,H=projections()
    small(ds,G,H)
    D=ds[152]
    infinity(D,G,H)
    for p0 in (1000000007,998244353):
        modular(D,G,H,p0)
    finite(D,G,H)
    last(vals,G,H)


if __name__=="__main__":
    main()
