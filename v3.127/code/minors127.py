"""Reconstruct both integer minors by exact Lagrange interpolation."""
import limit
from flint import fmpz, fmpz_mat, fmpz_poly
from anti127 import minor, stored, check_gcd

def interpolate(A,L):
 vals=[]
 fact=fmpz(1);Ch=fmpz(1)
 for i in range(L+1):
  y=fmpz_mat([[x(i) for x in row] for row in A]).det()
  vals.append((-1)**(L-i)*Ch*y)
  fact*=max(i,1)
  Ch=Ch*(L-i)//(i+1)
 def tree(i,j):
  if i==j:return fmpz_poly([-i,1]),fmpz_poly([vals[i]])
  mid=(i+j)//2
  l,a=tree(i,mid);r,b=tree(mid+1,j)
  return l*r,l*b+r*a
 num=tree(0,L)[1]
 out=num//fact
 assert out*fact==num
 for n in (-11,L+2):assert out(n)==fmpz_mat([[x(n) for x in row]for row in A]).det()
 return out

if __name__=='__main__':
 for i,bound in enumerate([791,852]):
  A=minor(i)
  L=sum(max(x.degree() for x in col) for col in zip(*A))
  assert L==bound
  f=interpolate(A,L)
  assert f==stored(i)
  print("Minor",i,"bound",L,"points",L+1,"extra points",-11,L+2,"matched coefficients",f.degree()+1)
 check_gcd()
