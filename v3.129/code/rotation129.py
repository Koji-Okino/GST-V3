"""Build the order-four ratio tests. Code x,y stand for paper X,Y respectively."""
import limit, json, math
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
from flint import fmpz_mpoly_ctx,nmod_mat,fmpz_poly
import construct129 as a
C=fmpz_mpoly_ctx.get(('d','z','x','y','r'))
d,z,x,y,r=C.gens()
def make():
 u,v=z+d,z-d
 X,Y=2*x+2*d,2*x-2*d
 P=1+2*z*x+(1-2*z)*y
 p,q=P+2*d*y,P-2*d*y
 mod=d*d+z*z
 K=((1+u*u)*X+(1-2*u)*p)%mod
 ell=K+p+q-2*X-2*Y
 assert ell==lead
 tests=a.specialize(a.reconstruct(),(u,v,X,p,Y,q),r,mod)
 for i,g in enumerate(tests):
  if i>=6:g=a.exact(g,d)
  assert not g.degrees()[0]
  g=g.primitive()[1]
  power=min(m[1] for m in g.monoms());g=g//z**power
  assert bool(g%K)==(i<9)
  if i>=9:g=a.exact(g,K)
  g=g.primitive()[1]
  assert power==[0,0,3,1,1,4,1,1,2,0,0,1][i]
  yield g
def deg(g):return int(max(m[2]+m[3] for m in g.monoms()))
def mon(n):return [(i,j) for i in range(n+1) for j in range(n-i+1)]
def rows(G,n):
 cols=mon(n)
 rows=[]
 for g in G:
  d={}
  for (b,k,i,j,e),c in g.terms():
   assert b==e==0
   d.setdefault((int(i),int(j)),fmpz_poly())[int(k)]=c
  for i,j in mon(n-deg(g)):
   rows.append([d.get((l-i,m-j),fmpz_poly()) for l,m in cols])
 return rows
P=1+2*z*x+(1-2*z)*y
lead=-4*z**3-4*z*z*x+8*z*z*y+6*z*x-8*z*y-2*z-6*x+3*y+3
Y=(2*x-P)**2+4*z*z*(1-y)**2
u,v=z+d,z-d
mod=d*d+z*z
target=lead*Y**2*(lead-2*P+8*x)**2
G=list(make())
for h in G+[target]:
 def sub(h):
  D=1-2*z+2*d;N=-1+2*z*d
  a=h.compose(d,z,-d,y,r)%mod
  n=int(a.degrees()[3])
  return not sum(c*d**int(i)*z**int(j)*N**int(k)*D**(n-int(k)) for (i,j,l,k,m),c in a.terms())%mod
 assert sub(h) and sub(h.derivative("x")) and sub(h.derivative("y")) and not h.subs({"x":1,"y":1})
def matrix():
    assert [deg(g) for g in G]==[7,8,9,9,10,11,9,10,11,8,9,10]
    print('Degrees, both conjugate jets and the simple evaluation verified.')
    A=rows(G,12)
    assert (len(A),len(A[0]))==(115,91)
    return A

def minor(A,i):
    p=1000003
    M=A if i==0 else [r[::-1] for r in A[::-1]]
    B=nmod_mat([[int(f(7)%p) for f in row] for row in M],p)
    def piv(B):
        r,m=B.rref()
        assert m==84
        return [next(i for i in range(r.ncols()) if r[j,i]) for j in range(m)]
    I,J=piv(B.transpose()),piv(B)
    return [[M[u][v] for v in J] for u in I]

def bounds(A):
    L=sum(max(f.degree() for f in col) for col in zip(*A))
    def sq(row):
        return sum(sum(abs(int(v)) for v in f.coeffs())**2 for f in row)
    H=math.isqrt(math.prod(sq(row) for row in A))
    return L,H

def path(i):
    return ROOT/'data'/('minor%d.json'%i)

def stored(i):
    values=json.loads(path(i).read_text('ascii'))
    assert values[-1] and all(type(v) is int for v in values)
    return fmpz_poly(values)

if __name__=='__main__':
    from flint import fmpz_mat
    M=matrix()
    for i,(L0,bits,degree) in enumerate([(1660,2423,1340),(1654,2578,1321)]):
        A=minor(M,i)
        L,H=bounds(A)
        assert (L,H.bit_length())==(L0,bits)
        f=stored(i)
        assert f.degree()==degree and max(abs(v) for v in f.coeffs())<=H
        for t in [-17,-3,-1,0,1,2,7,11,29]:
            assert f(t)==fmpz_mat([[g(t) for g in row] for row in A]).det()
        print('Minor',i,'degree',degree,'upper bound',L,'height bits',bits,'9 direct integer values verified.')
