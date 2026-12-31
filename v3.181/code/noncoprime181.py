"""Relation rows, nine symbolic minors, and supplementary ranks in the full ring."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
import sympy as sp
from functools import cache
from fractions import Fraction
from math import gcd,lcm
from flint import fmpz_mat

@cache
def mon(e,w):
    if w==0:
        return ((),)
    if e<2 or w<2:
        return ()
    return mon(e-1,w)+tuple(p+(e,) for p in mon(e,w-e))

def times(P,Q):
    return tuple(sorted(P+Q))

@cache
def power(e,q,w):
    # Y=(1+sum x_j t^j)^(q/e), from e W Y'=q W' Y.
    if w==0:
        return {():Fraction(1)}
    a={}
    for j in range(2,min(e,w)+1):
        c=Fraction(q*j-e*(w-j),e*w)
        for p,v in power(e,q,w-j).items():
            r=times(p,(j,))
            a[r]=a.get(r,0)+c*v
    return {p:v for p,v in a.items() if v}

def column(poly,p=()):
    scale=lcm(*(x.denominator for x in poly.values()))
    return {times(m,p):int(x*scale) for m,x in poly.items()}

def image(e,m,w):
    return [column(power(e,m,m+i),p)
            for i in range(1,e) for p in mon(e,w-m-i)]

def rank(cols):
    if not cols:return 0
    rows=sorted(set().union(*cols))
    index={p:j for j,p in enumerate(rows)}
    mat=fmpz_mat(len(rows),len(cols))
    for i,col in enumerate(cols):
        for p,c in col.items():
            mat[index[p],i]=c
    return mat.rank()



@cache
def syz(e,m,j):
 w=m+j
 c=[(i,p) for i in range(1,e) for p in mon(e,j-i)]
 x=[0,0]+list(sp.symbols('x2:'+str(e+1)))
 M=sp.Matrix([[sum(v for k,v in power(e,m,m+i).items() if tuple(sorted(k+p))==t) for i,p in c] for t in mon(e,w)])
 return [[sum(v*sp.prod(x[r] for r in p) for (k,p),v in zip(c,h) if k==i)for i in range(1,e)] for h in M.nullspace()]

u,b,v,y,T,s=sp.symbols('u b v y T s')
def ff(z,h):
 return sp.S.One*sp.prod(z-i for i in range(h))
def matrix(e,m,j,g,rows):
 d=e//2
 N=(s+j-g)/2
 q=s+j-3
 W=sp.expand((T**d+u*T**(d-2)+(b*T**(d-3) if d>=3 else 0))**2+y*T**(e-3)+v*T**(e-4))
 X=[W.coeff(T,e-i) for i in range(2,e+1)]
 sub=dict(zip(sp.symbols('x2:'+str(e+1)),X))
 cols=[(s,H) for H in syz(e,m,j)]+[(q,[sp.Symbol('x2')])]
 if (e,m,j)!=(4,6,7):cols.append((q,[0,0,1]))
 def raw(t,H,row):
  # Extract the row after dividing by binomial(z,N) as in equation (27).
  B,h,k=row
  z=t/d
  result=0
  for p in H:
   for (a,bb,hh,kk),c in sp.Poly(sp.sympify(p).subs(sub),u,b,v,y).terms():
    r,l,n=B-bb,h-hh,k-kk
    if min(r,l,n)<0:continue
    K=a+(3*B+4*h+3*k-g)//2-r
    L=2*(l+n)
    # At the least allowed s the remaining u exponent is already nonnegative.
    low=next(m0 for m0 in range(m+1,m+20) if (m0+j)%2==g and m0%d and (m0+j-3)%d)
    assert N.subs(s,low)-K-r>=0
    assert K>=0
    f=ff(N,K)/ff(z,L)*(ff(z-N,L-K) if L>=K else 1/ff(z-N+K-L,K-L))
    result+=c*f*ff(z/2,l+n)*ff(N-K,r)/(sp.factorial(l)*sp.factorial(n)*sp.factorial(r))
  return result
 def entry(t,H,row):
  a=raw(t,H,row)
  if (e,m)==(4,6) and row==(0,0,2):a+=raw(t,H,(0,2,0))
  return sp.factor(a)
 return sp.Matrix([[entry(t,H,row) for t,H in cols] for row in rows])

cases=[(4,6,5),(4,6,7),(4,10,7),(6,9,8),(6,9,9),(8,12,11)]
max_roots={}
def minor(e,m,j,g):
 if e==4:
  rows=[(0,0,0),(0,1,0),(0,0,2) if m==6 else (0,2,0)]
 elif j==9:
  rows=[(g,0,0),(g,1,0),(1-g,0,1)]
 else:
  rows=[(g,0,0),(g+2,0,0),(g,1,0)]
 M=matrix(e,m,j,g,rows)
 assert not M.has(sp.Float)
 det=sp.factor(M.det(method='domain-ge'))
 assert det!=0
 # Each factor in numerator and denominator is linear with root <= m.
 for p in sp.fraction(det):
  for f,_ in sp.factor_list(p,s)[1]:
   root=-f.subs(s,0)/f.coeff(s,1)
   assert sp.degree(f,s)==1 and root<=m
   max_roots[e,m,j]=max(max_roots.get((e,m,j),root),root)
 print(e,m,j,g,det)

for e,m in [(4,6),(4,10),(6,9),(8,12)]:
 for j in range(1,e+4):
  assert len(syz(e,m,j))==int((e,m,j) in cases)+int((e,m,j)==(4,6,7))
for e,m,j in cases:
 for g in ([0,1] if e>4 else [0]):
  minor(e,m,j,g)
assert [max_roots[key] for key in cases]==[6,sp.Rational(-3,2),2,-1,3,-6]
print('All nine determinants are nonzero for s > m.')

# Supplement. Use rational ranks of unprojected coefficient spaces.
counter=0

for e,m in [(4,6),(4,10),(6,9),(8,12)]:
 z=[0,0]+list(sp.symbols('x2:'+str(e+1)))
 rows={j:syz(e,m,j) for j in range(e+1,e+4)}
 for s in range(m+1,m+13):
  if s%gcd(e,m)==0:continue
  for q in range(s+e-2,s+e+1):
   if q%gcd(e,m)==0:continue
   j=q+3-s
   if not rows[j]:continue
   w=q+3
   b=image(e,m,w)
   def row_polynomial(row):
    out={}
    for i,entry in enumerate(row,1):
     for t,a in sp.Poly(entry,*z[2:]).terms():
      mult=tuple(k for k,v in enumerate(t,2) for _ in range(v))
      for key,wgt in power(e,s,s+i).items():
       term=times(mult,key)
       out[term]=out.get(term,0)+Fraction(a)*wgt
    return column(out)
   ls=[row_polynomial(A) for A in rows[j]]
   a=column(power(e,q,q+1),(2,))
   c=column(power(e,q,q+3))
   rb=rank(b)
   if (e,m,j)==(4,6,7):
    assert len(mon(e,w))-rb==3 and rank(b+ls+[a])==rb+3
    assert len(mon(e,w-1))-rank(image(e,m,w-1))==1
    assert rank(image(e,m,w-1)+[column(power(e,q,w-1))])==len(mon(e,w-1))
   else:
    assert rank(b+ls+[a,c])==rb+3
   counter+=1
assert counter==39
print('Full-space comparisons:',counter)
