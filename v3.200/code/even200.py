"""Direct truncated-rectangle nonmembership via logarithmic differentiation.
Pass to the exchanged presentation whenever s<p.
"""
from pathlib import Path
from runpy import run_path
here=Path(__file__).resolve().parent
run_path(str(here/"limit.py"))
from math import gcd,isqrt
from flint import nmod_mat
from functools import cache
P=65537
assert all(P%d for d in range(2,isqrt(P)+1))
@cache
def pp(n,k):
 if n<0:return ()
 if not k:return ((),) if not n else ()
 return tuple(t+(i,) for i in range(1+n//k) for t in pp(n-i*k,k-1))
@cache
def rect(n,k,h):
 if n==0:return 1
 if n<0 or h<1 or k<1:return 0
 return rect(n,k-1,h)+rect(n-k,k,h-1)
def check(H,M,p,q):
 s=H-2;k=p
 a,b=H,M
 if s<p:s,k,a,b=p,s,M,H
 @cache
 def expand(A,n):
  if n==0:return {(0,)*k:1}
  acc={}
  for j in range(1,min(n,k)+1):
   f=((A+b)*j-b*n)*pow(b*n,-1,P)%P
   for u,v in expand(A,n-j).items():
    t=u[:j-1]+(u[j-1]+1,)+u[j:]
    acc[t]=(acc.get(t,0)+f*v)%P
  return {u:v for u,v in acc.items() if v}
 cnt=0
 for l in range(2,k*s-q+1,2):
  n=q+l
  idx={u:i for i,u in enumerate(pp(n,k))}
  ideals=[(j,t) for j in range(s+1,s+k+1) for t in pp(n-j,k)]
  X=nmod_mat(1+len(ideals),len(idx),P)
  for row,(j,t) in enumerate(ideals):
   for u,v in expand(a,j).items():
    X[row,idx[tuple(x+y for x,y in zip(t,u))]]=v
  for u,v in expand(q,n).items():
   X[len(ideals),idx[u]]=v
  rank=X.rank()
  for i in range(len(idx)):X[len(ideals),i]=0
  assert X.rank()==rank-1
  assert rank==1+len(idx)-rect(n,k,s),(H,M,p,q,l,rank)
  cnt+=1
  del X
 expand.cache_clear()
 return cnt
tot=0
for p in range(2,17):
 for M in range(p+2,2*p):
  for H in range(3,48//p+1):
   q=H*M-H-M-p*H
   if gcd(H,M)==1 and q>max(H,M):
    c=check(H,M,p,q)
    print(H,M,p,q,c,flush=True)
    tot+=c
assert tot==106
print('Verified',tot,'modulo',P)
