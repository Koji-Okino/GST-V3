"""Opposite endpoints. Exact characteristic-zero proof with modular upper bounds."""
import limit
from math import comb
from flint import fmpz, fmpz_poly, nmod_poly
from scale148 import ctx, u, m, n, chart, Kbuild, exact, minors, Q, multi, line, prop
from scale149 import swap, rows
from alternate_scale149 import pseudo_remainder, direct

A, B = u*u-u+1, u*u+u+1
C, E = u*u-u-1, u*u+u-1
P = u**5-u**4+u**3+2*u**2+2*u+4
T = u**5+u**4+u**3-2*u**2+2*u-4


def project(F, G):
    # Encode u as z and n as z^base. Unpack only the final resultant.
    d, e = F.degrees()[2], G.degrees()[2]
    base = F.degrees()[0]*e+G.degrees()[0]*d+1

    def pack(f):
        a, _, b, _, c, *_ = f.degrees()
        table = [[0]*(c*base+a+1) for _ in range(b+1)]
        for power, val in f.terms():
            table[power[2]][power[4]*base+power[0]] = val
        return [fmpz_poly(row) for row in table]

    U, V = pack(F), pack(G)
    assert 0 < d < e and U[-1] and V[-1]
    R = pseudo_remainder(V, U)
    s = U[-1]**(e-d+1)
    while len(R) > 1:
        W = pseudo_remainder(U, R)
        Z = [w//s for w in W]
        assert all(w == s*z for w,z in zip(W,Z,strict=True))
        U, R, s = R, Z, R[-1]**2
    assert len(U) == 2
    return ctx.from_dict({(i%base,0,0,0,i//base,0,0,0):c
                          for i,c in enumerate(R[0].coeffs()) if c})


def projections():
    x, p, y, q = chart(u,-u,m,n)
    K, L, _ = Kbuild(u,-u,m,n)
    L = exact(L,u**2)
    V, W = [exact(f,x*y*u**7) for f in minors(u,-u,m,n)]
    assert [(f.degrees()[0],f.degrees()[2],f.degrees()[4]) for f in (K,L,V,W)] == [
        (22,5,5),(24,6,6),(34,9,9),(31,8,8)]
    # Reflect before eliminating m. The projected pair G,H need not be invariant.
    def reflect(f):
        return f.compose(-u,ctx.gen(1),n,ctx.gen(3),m,ctx.gen(5),ctx.gen(6),ctx.gen(7))
    assert tuple(map(reflect,(x,p,y,q))) == (y,q,x,p)
    assert all(reflect(f) == -f for f in (K,L,V,W))
    assert [reflect(f) for f in (B,E,P)] == [A,C,-T]
    print("Reflection interchanges (x,p) with (y,q) and negates K,L,V,W.",flush=True)
    F = project(K,L)
    D = {d:f for f,_ in F.factor()[1] if (d:=f.degrees()[0]) in (3,5,8,12,20,119)}
    assert [D[i].degrees()[4] for i in (3,5,8,12,20,119)] == [1,2,2,3,5,27]
    prop(F, u**17*(u-3)*(u-1)*(u+1)**2*E*C**5*A**5*q
         *(D[3]*D[5]*D[12])**2*D[8]*D[20]*D[119])
    G, H = [exact(project(K,g),u**j) for g,j in ((V,13),(W,5))]
    G, H = [g//g.content() for g in (G,H)]
    assert [(g.degrees()[0],g.degrees()[4]) for g in (G,H)] == [(317,75),(291,68)]
    print("Six factors and projections (317,75), (291,68).", flush=True)
    return D,G,H


def small(D,G,H):
    a,b = u-1,u+1
    for i,r,s,want in [
        (3,272,245,u**6*(u*u-4)*a**9*B**12),
        (5,471,424,(u+3)**4*b**5*a**21*B**16*E**17),
        (8,749,679,b**7*u**12*a**21*(u*u+1)**2*B**16*E**17),
        (12,1053,951,b**2*u**6*a**9*B**24*C**12*E**26),
        (20,2081,1900,b**8*(u+3)**8*u**18*a**18*E**8*C**24),
    ]:
        R,S = [direct(swap(D[i]),swap(g)) for g in (G,H)]
        j = R.gcd(S)
        assert (R.degree(),S.degree()) == (r,s)
        assert j//j.content() == line(want)
        print("Direct", i, r, s, j.degree(), flush=True)


def reverse(F):
    d = max(e[0]-e[4] for e,c in F.terms())
    return d,ctx.from_dict({(0,d-e[0]+e[4],0,0,e[4],0,0,0):c for e,c in F.terms()})


def infinity(D,H):
    from scale150 import transform
    a,F = reverse(D)
    b,Y = reverse(H)
    assert (a,b) == (92,223)
    total = a*68+b*27+27*68
    assert total == 14113
    for c,i,j in [(2,27,67),(-1,25,61),(-2,25,50),(1,1,4)]:
        F,_,x = transform(F,c,1)
        Y,_,y = transform(Y,c,1)
        assert (x,y) == (i,j)
        total -= x*y
    assert total == 9525
    print("At infinity 14113 - 4588 = 9525.",flush=True)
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
 assert (N,M)==(15459,14113)
 ys,zs=[],[]
 for j in range(max(N,M)+1):
  x=9+j
  a=ev(A,x)
  if j<=N:ys.append(int(a.resultant(ev(B,x))))
  if j<=M:zs.append(int(a.resultant(ev(C,x))))
 U,V=map(interp,(ys,zs))
 assert (U.degree(),V.degree(),U.gcd(V).degree())==(10532,9525,1134)
 print("Modulo",p,"degrees 10532 9525, gcd 1134.",flush=True)
 return U,V
def taylor(P,f,root,N):
 vals=rows(P)
 h=len(vals)-1
 if root is None:vals=vals[::-1];a,b=fmpz_poly([]),1
 else:a,b=root
 powers=[a**j for j in range(h+1)]
 layers=[{} for _ in range(N)]
 for j in range(min(h+1,N)):
  if not a:z=vals[j]
  else:z=sum(comb(k,j)*b**(h-k)*powers[k-j]*vals[k] for k in range(j,h+1))
  for i in range(N-j):
   rem=z%f
   for k,c in enumerate(rem.coeffs()):
    if c:layers[i+j][k,0,0,0,j,0,0,0]=c
   z=z.derivative()//(i+1)
   if not z:break
 j=next(i for i,t in enumerate(layers) if t)
 return j,[Q(ctx.from_dict(t)) for t in layers[j:]]
def layers(Z,f):
 i,B=Z
 f=Q(f)
 z=B[0]
 out=[]
 a=0
 while z.degrees()[4]>0:
  for j in range(a+1):
   g=B[j]
   for _ in range(a-j):g=g.derivative(4)
   if g:z=multi([z,g],f,4)
  if z.degrees()[4]>0:
   p=multi([z,z.derivative(4)],f,4)
   out.append((z,p))
  a+=1
 return out


def child_totals(Fs,f):
    # A lower bound on the sum of products of orders of strict transforms.
    z = [layers(F,f) for F in Fs]
    special = [min(2*k+i-g.degrees()[4] for k,g in enumerate(b) if g) for i,b in Fs]
    out = []
    for j in (1,2):
        r = special[0]*special[j]
        for a,_ in z[0]:
            for c,_ in z[j]:
                e = multi([a,c],Q(f),4)
                r += e.degrees()[4]-multi([e,e.derivative(4)],Q(f),4).degrees()[4]
        out.append(r)
    return out


def finite(D,G,H):
    F = [swap(g) for g in (D,G,H)]
    aa = -64*u**4+96*u**3-112*u**2-72*u-92
    bb = -u**3-u**2+3
    assert not ((2*u+1)*aa-420)%P and not ((u*u+1)*bb-2*u+1)%T
    degree = 0
    for f,pts,want in [
        (u,[(-1,1),(3,2),(4,1),None],121),
        (u-1,[(1,2),(4,3)],109),
        (u+1,[(-3,2),(-4,1),None],24),
        (A,[None],12),
        (B,[None],120),
        (C,[(u-1,1),None],132),
        (E,[(8*u+4,5),None],166),
        (P,[(aa,105)],2),
        (T,[(bb,1)],2),
    ]:
        ff = line(f)
        assert ff.factor()[1] == [(ff,1)]
        assert all(g%f for g in (D,G,H))
        totals = [0,0]
        logs = []
        for pt in pts:
            root = None if pt is None else (line(pt[0]+u*0),pt[1])
            Fs = [taylor(g,ff,root,24) for g in F]
            orders = [z[0] for z in Fs]
            # Count only the children needed to attain the lower bound.
            extra = [0,0]
            if f==u-1 or (f==u+1 and pt==(-4,1)) or (pt is None and f in (B,E)):
                extra = child_totals(Fs,f)
            logs.append((orders,extra))
            for j in range(2):
                totals[j] += orders[0]*orders[j+1]+extra[j]
        assert min(totals) == want, (f,logs,totals)
        degree += ff.degree()*want
        print("Finite",f,logs,totals,flush=True)
    assert degree == 1134


def last(D,G,H):
    # At u^2+1=0 only D8 can have a common zero with G and H by (23),(29).
    f=u*u+1
    assert multi([Q(g%f) for g in (D[8],G,H)],Q(f),4)==1
    for f,p,a,k,Y,expected in [
        (u-2,1009,2,0,0*u,(74,67)),
        (u-3,1009,3,0,0*u,(75,68)),
        (B,1009,634,0,0*u,(62,56)),
        (E,1009,626,4,4-(2*u+1)*n,(61,55)),
        (P,1013,349,2,4-(2*u+1)*n,(75,68)),
    ]:
        assert fmpz(p).is_prime() and line(f).factor()[1]==[(line(f),1)]
        assert line(f)(a)%p == 0
        def image(g):
            return nmod_poly([int(c(a)%p) for c in rows(swap(g))],p)
        R,S = map(image,(G,H))
        # Compare with the degrees over Q[u]/(f), after specialization.
        assert ((G%f).degrees()[4], (H%f).degrees()[4]) == expected
        assert (R.degree(), S.degree()) == expected
        assert R.gcd(S).degree()==k
        if k:
            for g in (G,H):
                # Evaluation after clearing the denominator (2u+1) at each step.
                z=g%f
                for _ in range(k):
                    assert not z.resultant(Y,4)%f
                    z=z.derivative(4)
        print("Last test",f,R.degree(),S.degree(),k,flush=True)
    print("Opposite endpoints excluded.")


def main():
    D,G,H = projections()
    small(D,G,H)
    infinity(D[119],H)
    modular(D[119],G,H)
    finite(D[119],G,H)
    last(D,G,H)


if __name__ == "__main__":
    main()
