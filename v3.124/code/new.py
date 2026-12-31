import limit,json
from pathlib import Path
from shared123 import forms
from ratio123 import *
from itertools import combinations
root=Path(__file__).resolve().parents[1]
orders=json.loads((root/'data/remaining123.json').read_text())
def det(i,j):return tuple(sorted((i,j)))
def add(*terms):
 t=Counter()
 for k,row in terms:
  for a,b in row.items():t[a]+=b*k
 return {a:b for a,b in t.items() if b}
def atom(i,j):return {det(i,j):1}
def extra(w,d):
 n=len(w);hid=sorted(set(quadratic)-set(w.upper()))
 for degree,f in contrasts:
  if degree!=1:continue
  vis=[i for i,x in enumerate(w) if f[x]]
  if len(vis)<3:continue
  gaps=[(i,j%n) for i,j in pairwise(vis+[vis[0]+n]) if f[w[i]]*f[w[j%n]]*(-1)**(int(j>=n)+sum(1+(x.upper() in d) for x in (w+w)[i+1:j]))<0]
  assert len(gaps)==1
  a,b=gaps[0]
  def val(i):
   k=abs(f[w[i]])
   row={('v',i):1}
   if k>1:row[str(k if k<4 else 2)]=1+(k==4)
   for j,x in enumerate(w.upper()):
    if not f[x]:row[det(i,j)]=-1-(x in d)
   for x in hid:
    if not f[x]:row[x,i]=-1
   return row
  v={i:val(i) for i in vis}
  for i,j,k in combinations(sorted(vis,key=lambda i:(i-b)%n),3):
   yield [add((1,v[t]),(1,atom(l,r))) for t,l,r in [(j,i,k),(i,j,k),(k,i,j)]]
def groups(w,d):
 for i,j,k,l in combinations(range(len(w)),4):
  yield [{det(i,u):1,det(v,t):1} for u,v,t in [(k,j,l),(j,k,l),(l,j,k)]]
 yield from extra(w,d)
def make(w,d):
 s,e=forms(w,d);weak=[]
 for x,y,z in groups(w,d):
  for t in y,z:s.append(add((1,x),(-1,t)))
  for m,a,u,v in [(2,1,2,0),(3,1,-2,3),(3,2,-2,3),(4,1,8,-3),(4,3,8,-3)]:
   weak.append(add((m,x),(-a,y),(a-m,z),(-1,{'2':u,'3':v})))
 return s,e,weak
