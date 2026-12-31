"""Integer matrices for membership modulo each exceptional polynomial."""
import limit
from flint import fmpz_mat, fmpz_poly
from anti127 import factors, M, target, table

def block(rows,g):
 c=g.leading_coefficient();h=g.degree()
 b=fmpz_poly([g[i]*c**(h-1-i) for i in range(h)]+[1])
 mm=max(x.degree() for row in rows for x in row)
 y=fmpz_poly([0,1])
 def conv(x):
  return fmpz_poly([v*c**(mm-i) for i,v in enumerate(x.coeffs())])%b
 for row in rows:
  p=list(map(conv,row))
  for j in range(h):
   yield [f[i] for f in p for i in range(h)]
   if j<h-1:p=[(f*y)%b for f in p]

def ranks(g,goal):
 # Q[D]/(b), D = lc(g)*d. Compare after adjoining the target row.
 rows=list(block(M,g))
 T=list(block([table([goal])[0]],g))
 return fmpz_mat(rows).rank(),fmpz_mat(rows+[T[0]]).rank()

if __name__=='__main__':
 for coeff,expected in zip(factors,[84,84,158,83,156,154,332]):
  g=fmpz_poly(coeff)
  a,b=ranks(g,target)
  assert a==b==expected
  print('Low-to-high coefficients',coeff,'matrix',115*g.degree(),91*g.degree(),'ranks',a,b)
