"""Optional search for integer certificates. Read the retained words in order."""
import resource
soft,hard=resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS,(min(n for n in (soft,hard,27_500_000_000) if n>=0),hard))
import itertools as it, numpy as np
from scipy.optimize import linprog
from scipy.sparse import csc_matrix
from math import gcd,lcm
import sys,collections
from pathlib import Path
S=list(it.combinations(range(5),1))+list(it.combinations(range(5),2))
P=sorted(set(h for x in [(-1,0,0,0,1),(-1,-1,0,1,1),(-2,-1,1,1,1)] for h in it.permutations(x) if min(h)==-2 or next(y for y in h if y)>0))
P.sort(key=lambda h:(3 if min(h)==-2 else 2 if h.count(1)==2 else 1,h))
H=[[sum(h[i]for i in s) for s in S] for h in P]
def make(p,w,limit=9):
 a=list(map(int,p))
 k=[ord(x.upper())-65 for x in w]
 sign=[(1 if c.isupper() else -1)*(-1)**i for i,c in enumerate(w)]
 n=len(k)
 hidden=[i for i in range(15)if a[i]>k.count(i)]
 def b(i,j):
  assert i!=j
  return (min(i,j),max(i,j))
 for i,j in it.combinations(range(n),2):
  i1=(i+1)%n;j1=(j+1)%n
  if i1==j or j1==i:continue
  yield 20*i+j,0,0,1,[b(i,j),b(i1,j1)],[b(i,j1),b(i1,j)]
 for f,h in enumerate(H,1):
  q=9-sum(a[i] for i in range(15)if not h[i])
  if q>limit:continue
  obs=[i for i in range(n) if h[k[i]]]
  if len(obs)<2:continue
  gaps=[(i,j) for i,j in zip(obs,obs[1:]+obs[:1]) if h[k[i]]*sign[i]*h[k[j]]*sign[j]>0]
  if len(gaps)!=q:continue
  unknown=[j for j in hidden if not h[j]]
  fixed=[i for i in range(n) if not h[k[i]]]
  for x,y in it.permutations(obs,2):
   if any(x==i or x==j for i,j in gaps):continue
   e=[i if (i-x)%n<(y-x)%n else j for i,j in gaps]
   u,v=abs(h[k[x]]),abs(h[k[y]])
   yield 400*f+20*x+y,(u==2)-(v==2),(u==3)-(v==3),int(q>0), [x]+[(y,j+100) for j in unknown]+[b(y,j) for j in fixed+e],[y]+[(x,j+100) for j in unknown]+[b(x,j)for j in fixed+e]
QE=[]
for f in [Path(__file__).resolve().parents[1]/'data/quadrics.txt']:
 for l in open(f):
  weights=list(map(int,l.split()))
  vals=[];mu=[]
  for split in S:
   Y=[int(i in split)-int(4 in split) for i in range(4)]
   z=0;diff=[0]*4
   for (i,j),a in zip(it.combinations_with_replacement(range(4),2),weights):
    z+=a*Y[i]*Y[j];diff[i]+=a*Y[j];diff[j]+=a*Y[i]
   vals.append(z);mu.append(0 if z else 1 if any(diff) else 2)
  QE.append((vals,mu))
def more(p,w,limit=9):
 yield from make(p,w)
 a=list(map(int,p))
 k=[ord(x.upper())-65 for x in w];n=len(k)
 hidden=[i for i in range(15)if a[i]>k.count(i)]
 def b(i,j):
  assert i!=j
  return (min(i,j),max(i,j))
 for f,(h,mu) in enumerate(QE,46):
  q=18-sum(t*z for t,z in zip(a,mu))
  obs=[i for i in range(n) if h[k[i]]]
  if len(obs)<2 or q>len(obs):continue
  gaps=[]
  for i,j in zip(obs,obs[1:]+obs[:1]):
   if h[k[i]]*h[k[j]]*(-1)**sum(mu[k[r%n]]for r in range(i+1,j if j>i else j+n))<0:gaps.append((i,j))
  if len(gaps)>q:
   yield 400*f,0,0,1,[],[]
   return
  if len(gaps)!=q:continue
  unknown=[j for j in hidden for z in range(mu[j])]
  fixed=[i for i in range(n) for z in range(mu[k[i]])]
  for x,y in it.permutations(obs,2):
   if any(x==i or x==j for i,j in gaps):continue
   e=[i if (i-x)%n<(y-x)%n else j for i,j in gaps]
   u,v=abs(h[k[x]]),abs(h[k[y]])
   yield 400*f+20*x+y,(u==2)-(v==2)+2*((u==4)-(v==4)),(u==3)-(v==3),int(q>0), [x,x]+[(y,j+100) for j in unknown]+[b(y,j) for j in fixed+e],[y,y]+[(x,j+100) for j in unknown]+[b(x,j)for j in fixed+e]

def solve(p,w,limit=9):
 rows=list((more if limit==18 else make)(p,w));eq={};ri=[];ci=[];v=[]
 if len(rows)<1: return None
 for i,(tag,u,t,e,pos,neg)in enumerate(rows):
  for z,L in [(1,pos),(-1,neg)]:
   for j in L:
    ri.append(eq.setdefault(j,len(eq))+3);ci.append(i);v.append(z)
  for k,r in enumerate((e,u,t)):
   if r:ri.append(k);ci.append(i);v.append(r)
 for i,U in enumerate(((1,-3,2),(1,8,-5))):
  for k,s in enumerate(U):
   ri.append(k);ci.append(len(rows)+i);v.append(s)
 A=csc_matrix((v,(ri,ci)),shape=(len(eq)+3,len(rows)+2))
 cost=np.ones(A.shape[1]);cost[-2:]=1
 r=linprog(cost,A_eq=A,b_eq=[1]+[0]*(len(eq)+2),method='highs',options={'threads':1})
 if not r.success:return None
 ids=np.flatnonzero(r.x>1e-12)
 # Often common denominators are small. The support computation below is
 # optional. Only the separate, integer checker provides certificates.
 from fractions import Fraction
 f=[Fraction(float(r.x[i])).limit_denominator(1000000) for i in ids]
 den=lcm(*(s.denominator for s in f))
 weights=[int(s*den) for s in f]
 def exact(weights):
  if not weights or min(weights)<=0:return False
  totals=collections.Counter()
  for i,n in zip(ids,weights):
   for j in range(A.indptr[i],A.indptr[i+1]):
    totals[int(A.indices[j])]+=int(A.data[j])*int(n)
  return totals.pop(0,0)>0 and not any(totals.values())
 if not exact(weights):
  from sympy.polys.matrices import DomainMatrix
  from sympy import ZZ
  mat=DomainMatrix.from_list_sympy(A.shape[0]-1,len(ids),A[1:,ids].toarray().tolist()).to_sparse()
  basis=mat.nullspace().to_list()
  if len(basis)!=1:return None
  weights=[int(z) for z in basis[0]]
  g=gcd(*weights) * (1 if weights[0]>0 else -1)
  weights=[z//g for z in weights]
  if not exact(weights):return None
 return [(rows[i][0],n)for i,n in zip(ids,weights)if i<len(rows)]
if __name__=='__main__':
 import warnings
 warnings.filterwarnings('ignore',message='Unrecognized options detected.*')
 if len(sys.argv)!=3 or sys.argv[1] not in ('planes','all'):
  raise SystemExit('Usage: python3 seek_logs.py planes|all INPUT')
 for line in open(sys.argv[2]):
  if line.startswith('>'):p=line[1:].strip();continue
  if ' ' in line:p,w=line.split()
  else:w=line.strip()
  res=solve(p,w,9 if sys.argv[1]=='planes' else 18)
  print('0' if not res else ' '.join(str(i)+':'+str(n)for i,n in res),flush=True)
