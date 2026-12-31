"""Exact diagonal exclusion. The endpoint chart has K0 = 5.
In the ring below x,y denote m,n before symmetrization, S,P afterwards.
The temporary names X,P,Y,Q inside functions refer to endpoint entries.
"""
import limit
import functools
from flint import fmpz_mpoly_ctx, fmpz_poly, fmpq_poly, fmpq_mpoly_ctx
ctx=fmpz_mpoly_ctx.get(('u','v','x','p','y','q','r','t'))
u,v,x,p,y,q,r,t=ctx.gens()
def get(f,j,k):
 return ctx.from_dict({e[:j]+(0,)+e[j+1:]:a for e,a in f.terms() if e[j]==k})
def exact(a,b):
 q,m=divmod(a,b);assert not m;return q
def coeff(a,k):return get(a,6,k)
def basic(u,v,x,p,y,q):
 K = t-1
 I = t*K+r*((1-t)*x+t*q)
 L = t*K+r*((1-t)*p+t*y)
 A, B = t-r*u*p, K+r*v*q
 W, V = r*u**2*x-t, K+r*v**2*y
 Pstar = exact(L**2*W+A**2*I*K, r*t)
 Qstar = exact(I**2*V-B**2*L*t, r*K)
 Dstar = Pstar-Qstar
 a, b, c, d = [exact(poly.subs({'t': point}), r)
              for poly in (Dstar, Qstar) for point in (0, 1)]
 j = get(Qstar, 7, 2)
 h = get(Dstar, 7, 2)
 ell=(1+u*u)*x+(1-2*u)*p+p+q-2*x-2*y
 z = h*(j+ell)-ell*r*(b-a)
 G = a*z-h**2*c
 J = b*(z+ell*h)-h**2*d
 H=h*(a*d-b*c)-ell*a*b
 M=exact(I.resultant(L,7),r*r)
 return M,h,ell,a,b,c,d,j,z,G,J,H
m,n=x,y
def chart(u,v,m,n):
 return (4+(2*u-1)*m,2*u+1+(1+u*u)*m,4+(2*v-1)*n,2*v+1+(1+v*v)*n)
def calc(aa,bb,m,n):
 X,P,Y,Q=chart(aa,bb,m,n)
 M,h,ell,a,b,c,d,j,z,G,J,H=basic(aa,bb,X,P,Y,Q)
 A=exact((Q-Y)*G-(X-P)*J,M)
 B=exact((X*Y-P*Q)*G-(X-P)*H,M)
 C=exact((X*Y-P*Q)*J-(Q-Y)*H,M)
 return A,B,C,M,h,ell,a,b,c,d,j,z,G,J,H
def Kbuild(aa,bb,m,n):
 X,P,Y,Q=chart(aa,bb,m,n)
 A,B,C,M,h,ell,a,b,c,d,j,z,G,J,H=calc(aa,bb,m,n)
 out=[]
 for i,l in [(0,1),(0,2),(1,2)]:
  def minor(U,V):return coeff(U,i)*coeff(V,l)-coeff(U,l)*coeff(V,i)
  K=exact(minor(A,B),X-P)
  assert minor(A,C)==K*(Q-Y) and minor(B,C)==K*(X*Y-P*Q)
  out.append(K)
 return out
def rows(aa,bb,m,n):
 x,p,y,q=chart(aa,bb,m,n)
 u,v=aa,bb
 K=t-1;I=t*K+r*((1-t)*x+t*q);L=t*K+r*((1-t)*p+t*y)
 alpha,beta=r*u*p,1-r*v*q
 A,B,W,V=t-alpha,t-beta,r*u*u*x-t,t-1+r*v*v*y
 R, S, D, E=[],[],[],[]
 def red(Z,F):
  def project(z):
   f=ctxq.from_dict({(i[7],)+i[:7]:val for i,val in z.terms()})
   return f
  def reproject(z):
   return ctx.from_dict({i[1:]+(i[0],):val for i,val in z.terms()})
  return reproject(project(Z)%project(F))
 ctxq=fmpz_mpoly_ctx.get(('t','u','v','x','p','y','q','r'))
 for N,O in [((t-1)*r*u*x,(1-t)*beta),(t*(alpha-1),t*r*v*y),(t*(t-1),t*(t-1))]:
  rho=red(L*O*W+2*A*B*K*N,I)
  eta=red(I*N*V-2*A*B*t*O,L)
  R.append(exact(rho.subs({'t':0}),r*r*x))
  S.append(exact(eta.subs({'t':1}),r*r*y))
  D.append(R[-1]*q-exact(rho.subs({'t':1}),r*r))
  E.append(S[-1]*p-exact(eta.subs({'t':0}),r*r))
 C=[2*(r*u*x+beta),-2*(r*v*y+1-alpha),r*((1+u*u)*x-q)-2*beta]
 return R,S,D,E,C
def minors(aa,bb,m,n):
 X,P,Y,Q=chart(aa,bb,m,n)
 R,S,D,E,C=rows(aa,bb,m,n)
 mat=[[coeff(z,i) for i in range(3) for z in row] for row in [R,S,D,[r*k for k in D],E,[r*k for k in E],C,[r*k for k in C]]]
 @functools.lru_cache(None)
 def det(cols):
  if not cols:return ctx.constant(1)
  i=len(cols)-1
  return sum((-1)**(i+j)*mat[i][k]*det(cols[:j]+cols[j+1:]) for j,k in enumerate(cols) if mat[i][k])
 return [det(tuple(k for k in range(9) if k!=j)) for j in (5,8)]
def det3(R,S,T):
 return sum(R[i]*(S[i-2]*T[i-1]-S[i-1]*T[i-2]) for i in range(3))
def minors3(A,T):
 def det3m(i,j,k):
  return det3(*[[coeff(f,L) for L in (i,j,k)] for f in (A,r*A,T)])
 return [det3m(*k) for k in [(0,1,2),(0,1,3),(0,2,3),(1,2,3)]]
def symm(f):
 sym=lambda poly:poly.compose(u,v,n,p,m,q,r,t)
 assert sym(f)==f
 U=[2+0*m,m]
 for i in range(2,f.degrees()[2]+1):U.append(m*U[-1]-n*U[-2])
 g=sum(k*u**a*n**j*(U[i-j] if i>j else 1) for (a,_,i,_,j,_,_,_),k in f.terms() if i>=j)
 assert g.compose(u,v,m+n,p,m*n,q,r,t)==f
 return g
ctxq=fmpq_mpoly_ctx.get(ctx.names())
def Q(f):
 return ctxq.from_dict(f.to_dict())
def vec(f,ind):
 z=[0]*(f.degrees()[ind]+1)
 for e,k in f.terms():z[e[ind]]=k
 return fmpq_poly(z)
def inv(f,E):
 g,b,c=vec(f,0).xgcd(vec(E,0))
 assert g==1,(f,E,g)
 return ctxq.from_dict({(i,0,0,0,0,0,0,0):k for i,k in enumerate(b.coeffs())})
def getq(f,j,k):
 return ctxq.from_dict({e[:j]+(0,)+e[j+1:]:a for e,a in f.terms() if e[j]==k})
def polygcd(A,B,E,ind):
 X=ctxq.gen(ind)
 A,B=A%E,B%E
 while B:
  d=B.degrees()[ind]
  B=B*inv(getq(B,ind,d),E)%E
  while A and A.degrees()[ind]>=d:
   k=A.degrees()[ind]
   A=(A-getq(A,ind,k)*X**(k-d)*B)%E
  A,B=B,A
 if not A:return A
 return A*inv(getq(A,ind,A.degrees()[ind]),E)%E
def multi(polys,E,j):
 return functools.reduce(lambda a,b:polygcd(a,b,E,j),polys)
def substitute(f,a,j,E):
 z=ctxq.constant(0)
 for k in range(f.degrees()[j],-1,-1):
  z=(z*a+getq(f,j,k))%E
 return z
def valrows(f):
 z=[[0]*(f.degrees()[0]+1) for j in range(f.degrees()[2]+1)]
 for e,k in f.terms():z[e[2]][e[0]]=k
 return [fmpz_poly(p) for p in z]

def interpolate(f,g):
 # Coefficients of S^j have u-degree at most D+j for D=34 and 106 or 104.
 a,b=f.degrees()[2],g.degrees()[2]
 F,G=valrows(f),valrows(g)
 d=max(k.degree()-i for i,k in enumerate(F))
 e=max(k.degree()-i for i,k in enumerate(G))
 N=b*d+a*e+a*b
 assert (a,d)==(10,34) and (b,e,N) in ((30,106,2380),(28,104,2272))
 def value(i):
  Z=[fmpz_poly([k(i) for k in row]) for row in (F,G)]
  assert Z[0].degree()==a and Z[1].degree()==b
  return Z[0].resultant(Z[1])
 y=[value(i) for i in range(9,N+10)]
 first=[];fac=1
 for i in range(N+1):
  z,rem=divmod(y[0],fac);assert not rem
  first.append(z)
  fac*=i+1
  y=[s-z for z,s in zip(y,y[1:])]
 poly=fmpz_poly([])
 for i in range(N,-1,-1):
  poly=poly*fmpz_poly([-9-i,1])+first[i]
 assert poly(N+11)==value(N+11)
 return poly//poly.content()

def deg(f):
 assert all(not f.degrees()[i] for i in (1,3,5,6,7))
 return tuple(f.degrees()[j] for j in (0,2,4))

def prop(f,g):
 assert f and g and f*g.leading_coefficient()==g*f.leading_coefficient()

def line(f):
 assert all(not k for k in f.degrees()[1:])
 return fmpz_poly([int(x) for x in vec(f,0).coeffs()])

def residual(f,barred):
 assert f
 for a in barred:
  while not f%a:
   f=f//a
 return f//f.content()

def main():
 X,P0,Y,Q0=chart(u,v,m,n)
 assert (1+u*u)*X+(1-2*u)*P0==(1+v*v)*Y+(1-2*v)*Q0==5
 A0,B0,C0=calc(u,v,m,n)[:3]
 assert [f.degrees()[6] for f in (A0,B0,C0)]==[2,2,2]
 full=Kbuild(u,v,m,n)
 assert [max(e[2]+e[4] for e in f.to_dict()) for f in full]==[7,8,9]
 assert [len(f) for f in full]==[4276,6708,11418]
 print("Three quadratic quotients and all nine minors verified. Direction degrees 7 8 9.")
 X,P0,Y,Q0=chart(u,u,m,n)
 K,L,N=[symm(exact(f.compose(u,u,m,p,n,q,r,t),m-n)) for f in full]
 V,W=[symm(exact(f,X*Y)) for f in minors(u,u,m,n)]
 assert [deg(f) for f in (K,L,N,V,W)]==[(22,4,2),(26,5,3),(30,6,4),(41,9,6),(38,8,6)]
 print("Diagonal equations in u,S,P:",*[deg(f) for f in (K,L,N,V,W)])
 psi=u*u-u-1;chi=u*u-u+1
 ell=(u*u-4*u+3)*m+4*u-9
 # The last column of (25) lists the divisors used in the elimination.
 # Compute the content of N from its coefficients in S,P and keep N intact.
 coeffs={}
 for exp,value in N.terms():
  coeffs.setdefault((exp[2],exp[4]),fmpz_poly([]))[exp[0]]=value
 assert functools.reduce(lambda a,b:a.gcd(b),coeffs.values())==line(u*u*psi)
 print("Content of N in S,P verified: u^2*(u^2-u-1). No division of N.")
 k=exact(K,(u-1)*psi)
 l=exact(L,u*u*(u-1)*psi)
 v0,w0=[exact(f,u**7) for f in (V,W)]
 first=k.resultant(l,4)
 mixed={deg(f):f for f,e in first.factor()[1] if deg(f)[1]}
 f4,f5,f44=[mixed[a] for a in ((4,1,0),(5,1,0),(44,10,0))]
 prop(first,u**4*psi**6*chi*ell**2*f4**3*f5*f44)
 G,H=[exact(k.resultant(d,4),u**8*(u-1)) for d in (v0,w0)]
 assert [deg(f) for f in (G,H)]==[(136,30,0),(132,28,0)]
 print("First resultant factored. Other projection degrees (136,30) and (132,28).")
 d5=u**5+u**4+u**3-2*u**2+2*u-4
 d13=10*u**13-51*u**12+76*u**11+94*u**10-452*u**9+446*u**8+252*u**7-722*u**6+136*u**5+502*u**4-208*u**3-180*u**2+64*u+32
 forbidden=[line(b) for b in (u,u-1,psi,chi)]
 for f,expected in [(f4,(u-2)*d13),(f5,(u+1)**2*(u-3)**8),(f44,(u-2)*(u+1)**4*(u-3)**24*d5**2)]:
  if f==f44:
   g,h=[interpolate(f,w) for w in (G,H)]
   assert (g.degree(),h.degree())==(1744,1655)
  else:
   g,h=[line(f.resultant(w,2)) for w in (G,H)]
  d=residual(g.gcd(h),forbidden)
  assert d in (line(expected),-line(expected))
  print("Degrees in u for",deg(f)[:2],g.degree(),h.degree(),"residual gcd",d.degree())
 # Cases u = 1 and psi = 0 use supplementary equations.
 A=calc(u,u,m,n)[0]
 assert not coeff(A,0)%(u-1)
 F1,F2=[symm(exact(coeff(A,i),m-n)) for i in (1,2)]
 T=det3(*rows(u,u,m,n)[2:])
 assert T.degrees()[6]==3
 T0,T1=[symm(exact(h,(m-n)**2)) for h in minors3(A,T)[:2]]
 assert [deg(d) for d in (T0,T1)]==[(36,7,4),(40,8,5)]
 for f,d in zip((u-1,u-3,u+1,u-2,chi,psi,d5,d13),(0,0,2,1,0,5,1,1)):
  E=Q(f)
  assert len(line(f).factor()[1])==1 and line(f).factor()[1][0][1]==1
  ds=[K,L,N,V,W]
  if f==u-1:ds=[F1,F2,N,V,W]
  if f==psi:ds=[T0,T1,V,W]
  if f==d13:
   Z=polygcd(ctxq.constant(0),Q(f4),E,2)
  elif f==d5:
   Z=multi([Q(g) for g in (f44,G,H)],E,2)
  else:
   red=[p%f for p in ds]
   assert all(red)
   Z=multi([Q(red[0].resultant(g,4)) for g in red[1:]],E,2)
  assert Z.degrees()[2]==d
  if d==0:
   print("Endpoint factor",str(f),"sum gcd 0")
   continue
  var=ctxq.gen(2)
  if f==psi:
   roots=[Q(8-6*u)/5,Q(3-11*u)/5]
   assert not (Z-(var-roots[0])*(var-roots[1])**4)%E
  else:
   roots=[-getq(Z,2,d-1)/d]
   assert not (Z-(var-roots[0])**d)%E
  for j,s in enumerate(roots):
   D=multi([substitute(Q(g),s,2,E) for g in ds],E,4)
   mult=2 if f==psi and j==1 else 1
   assert D.degrees()[4]==mult
   root=-getq(D,4,mult-1)/mult
   assert not (D-(ctxq.gen(4)-root)**mult)%E
   collapse=(f==u-2 or f==d13 or (f==psi and not j))
   obstruction=m*m-4*n if collapse else symm(X*Y)
   assert not substitute(substitute(Q(obstruction),s,2,E),root,4,E)
   print("Endpoint factor",str(f),"sum gcd",d,"product gcd",mult,
         "m=n" if collapse else "xy=0")
 print("All eight endpoint factors excluded.")

if __name__=='__main__':
 main()
