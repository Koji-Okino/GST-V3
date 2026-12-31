"""Certify (u^2-1) divides E(u,v) by 327 exact nodes at each sign."""
import limit
from endpoint137 import tests, mons, W, exact, z as u, fmpz_poly as Z, fmpz_mat
def specialize_axis(inputs):
 # Divide only the u columns. This is polynomial for all u, even u=-1.
 out=[[],[]]
 for _,f in inputs:
  d=max(i+j for _,_,_,_,i,j in f.to_dict())
  for a,b in mons(9-d):
   row=[{},{}]
   terms={}
   for (_,_,k,l,i,j),c in f.to_dict().items():
    g=terms.setdefault((i+a,j+b,l),Z([]))
    g[k]=c
   T=Z([0,1]);w=W(T)
   for (i,j,l),g in terms.items():
    h=exact(g,w**max(i-7,0))
    for idx,e in enumerate((1,-1)):
     p=row[idx].setdefault((i,j),Z([]))
     p[l]=h(e)
   for idx in range(2):
    out[idx].append([row[idx].get(ij,Z([])) for ij in mons(9)])
 return out
def verify():
 for sign,M in zip((1,-1),specialize_axis(list(tests())),strict=True):
  assert len(M)==55
  for k in range(2,329):
   assert W(k)*(k-sign)*((k*k-1)*sign-k*k)
   assert not fmpz_mat([[f(k) for f in row] for row in M]).det(),(sign,k)
  print('u =',sign,'327 exact zero determinants after u-column division.',flush=True)
if __name__=='__main__': verify()
