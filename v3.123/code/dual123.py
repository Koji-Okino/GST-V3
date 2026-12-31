import limit
from affine123 import eq,twice,translated,Rational
from collections import defaultdict
def step(B,F):
 # A functional with zero constant component is specified by 13 contractions in B.
 rows=defaultdict(dict)
 for j,v in enumerate(B):
  for m,c in v.items():
   for i in range(13):
    key=tuple(sorted(m+(i,)))
    rows[key][13*j+i]=c
 piv={}
 def reduce(r):
  r={k:v%101 for k,v in r.items() if v%101}
  while r:
   k=max(r)
   if k not in piv:
    piv[k]={i:v*pow(r[k],-1,101)%101 for i,v in r.items()}
    return
   a=r[k]
   for i,v in piv[k].items():
    r[i]=(r.get(i,0)-a*v)%101
    if not r[i]:del r[i]
 for m,r in rows.items():
  for i in set(m):
   if i==m[0]:continue
   t=list(m);t.remove(i)
   a={k:v for k,v in r.items() if k%13==m[0]}
   for k,v in r.items():
    if k%13==i:a[k]=-v
   reduce(a)
 for f in F:
  a=defaultdict(int)
  for m,c in f.items():
   for k,v in rows.get(m,{}).items():
    if k%13==m[0]:a[k]+=v*int(c.p)*pow(int(c.q),-1,101)
  reduce(a)
 out=[{():1}]
 for k in set(range(13*len(B)))-piv.keys():
  x={k:1}
  for i in sorted(piv):x[i]=-sum(x.get(j,0)*v for j,v in piv[i].items())%101
  b={}
  for m,r in rows.items():
   c=sum(x.get(j,0)*v for j,v in r.items() if j%13==m[0])%101
   if c:b[m]=c
  out.append(b)
 return out
for pt in twice:
 F=[dict(translated(f,[Rational(x,2) for x in pt])) for f in eq]
 B=[{():1}];D=[1]
 for i in range(10):
  B=step(B,F);D.append(len(B))
  if D[-1]==D[-2]:break
 print(D,flush=True)
