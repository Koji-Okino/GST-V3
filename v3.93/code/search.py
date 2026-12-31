"""Optional LP discovery. Exact proof checking is in vieta.py and second.py."""
from rebuild import ROOT
import vieta
from itertools import product,combinations,permutations
from collections import Counter
from functools import lru_cache
import numpy as np
import scipy.optimize as so
edges=[''.join(t) for t in combinations('12345',2)]
S=dict(zip('ABCDEFGHIJKLMNO',list('12345')+edges))
data=list(map(str.split,(ROOT/'data/survivors.txt').read_text(encoding='ascii').splitlines()))
@lru_cache(None)
def sym(p):
 out=[]
 for b in permutations('12345'):
  tab=''.join(list(S)[list(S.values()).index(''.join(sorted(b[int(i)-1] for i in v)))] for v in S.values())
  if ''.join(p[ord(c)-65] for c in tab)==p:out.append(str.maketrans('ABCDEFGHIJKLMNOabcdefghijklmno',tab+tab.lower()))
 return out
def rooted(z):
 i=z.upper().index('A')
 s=z[i:]+z[:i].swapcase()
 return s if s[0]=='A' else s.swapcase()
def orbit(p,w):
 return {rooted(u.translate(tab)) for tab in sym(p) for u in (w,w[::-1])}
@lru_cache(None)
def prep(p,mc):
 d=dict(zip(S,map(int,p)));coefs=[]
 import math
 for coef in product(range(-mc,mc+1),repeat=5):
  if sum(coef) or next((v for v in coef if v!=0),-1)<0 or math.gcd(*coef)!=1:continue
  x={c:sum(coef[int(i)-1] for i in s) for c,s in S.items()}
  h=''.join(c for c in x if x[c]==0 and d[c])
  deg=9-sum(d[c] for c in h)
  if deg>7:continue
  coefs.append((coef,x,h,deg))
 return coefs
def fit(p,w,mc):
 vals=[]
 for coef,x,h,deg in prep(p,mc):
  vis=[(i,(-1)**c.islower()*(1 if x[c.upper()]>0 else -1)) for i,c in enumerate(w) if x[c.upper()]]
  if not vis:continue
  arcs=[(i,j%len(w)) for (i,s),(j,t) in zip(vis,vis[1:]+[(vis[0][0]+len(w),-vis[0][1])]) if s*(-1)**(j-i-1)!=t]
  if deg==len(arcs):vals.append((coef,x,h,arcs))
 return vals
def test(p,w,rot,vals):
 n=len(w); inf=w[rot].upper()
 idx={c:[i for i,v in enumerate(w) if c==v.upper()] for c in S}
 k=n
 for c,z in zip(S,p):
  if len(idx[c])<int(z):
   idx[c]+=[k];k+=1
 A=[];b=[];tags=[]
 def row(v,c,tag):
  A.append(v);b.append(c);tags.append(tag)
 Q=np.eye(k+4)
 for i in range(1,n-1): row(Q[(rot+i)%n]-Q[(rot+i+1)%n],-1,(rot+i)%n)
 for coef,x,h,arcs in vals:
  if not x[inf]:continue
  z=sum(coef[j]*Q[k+j] for j in range(4))/x[inf]-sum(Q[i] for c in h for i in idx[c])
  if all(i!=rot for i,j in arcs):row(sum(Q[i] for i,j in arcs)-z,-bool(arcs),[list(coef),-1])
  if all(j!=rot for i,j in arcs):row(z-sum(Q[j] for i,j in arcs),-bool(arcs),[list(coef),1])
 W=np.array(A); b=np.array(b)
 sol=so.linprog(np.ones(len(b)), A_eq=np.vstack([W.T,b]),b_eq=np.r_[np.zeros(W.shape[1]),-1])
 if sol.success:
  from fractions import Fraction
  from math import lcm
  idx=[i for i,u in enumerate(sol.x) if u>1e-7]
  coeff=[Fraction(float(sol.x[i])).limit_denominator(5000000) for i in idx]
  den=lcm(*(v.denominator for v in coeff))
  return [[int(v*den),tags[i]] for i,v in zip(idx,coeff)]
def batch(mc,target):
 import json
 seen=set();cnt=Counter();success=Counter()
 with open(target,'x',encoding='ascii',newline='\n') as out:
  for i,(p,w) in enumerate(data,1):
   if (p,w) in seen:continue
   o=orbit(p,w)
   v=[j for j,(pp,ww) in enumerate(data,1) if p==pp and ww in o]
   seen.update((p,z) for z in o)
   cnt[p]+=len(v)
   vals=fit(p,w,mc)
   for j in range(len(w)):
    z=test(p,w,j,vals)
    if z:
     vieta.verify(p,w,j,z)
     success[p]+=len(v)
     print(json.dumps([i,p,w,v,j,z],separators=(',',':')),file=out,flush=True)
     break
 print("Profile input covered")
 for p in sorted(cnt): print(p,cnt[p],success[p])
 print("All proposed identities passed the exact position check.")
 from hashlib import sha256
 digest=sha256(open(target,'rb').read()).hexdigest()
 print("Proposed file SHA-256",digest)
 print("Identical to archived certificate file:",digest==sha256((ROOT/'data/vieta.jsonl').read_bytes()).hexdigest())
if __name__=='__main__':
 import sys
 if len(sys.argv)!=2: raise SystemExit('Usage: python3 -B code/search.py NEW_FILE')
 batch(2,sys.argv[1])
