"""Exact sign tests at visible marks. All NumPy entries are Python integers."""
import limit, itertools
from math import gcd
import crosscheck121 as c
import numpy as np
from cyclic122 import run as cyclic

def build(w,d,q,r):
 marks=[i for i,ch in enumerate(w.upper()) if ch not in (q,r)]
 hidden=[ch for ch in c.quadratic if ch not in w.upper()]
 vars=marks+hidden+['total']; n=len(vars)
 path=[(w.upper().index(q)+i)%len(w) for i in range(1,len(w))]
 pos=path.index(w.upper().index(r))
 a,b,e=c.axis(w,d,q,r,vars)
 f,g,_=c.axis(w,d,r,q,vars)
 Id=np.eye(n,dtype=object); T=Id[0]
 mul=lambda a,b:np.outer(np.asarray(a,dtype=object),np.asarray(b,dtype=object)).ravel()
 C=mul(T,T)
 # C denotes the product of the two coordinates at mark A, hence -1.
 S=[mul(u,v) for u in a for v in f];V=[]
 E=[mul(u,v)for u in b for v in Id]+[mul(u,v)for v in g for u in Id]
 E+= [mul(u,u)-C for u in Id[1:len(marks)]]
 opts=[]
 def side(j):return -1 if path.index(j)<pos else 1
 # The flag is the weak sign of the first root sum.
 def branch(X,p,evals):
  group=[]
  for sig in (1,-1):
   sy=-p*sig
   cond=[sig*mul(X,-np.array(v,dtype=object)) for v in f]+[sy*mul(-np.array(u,dtype=object),X) for u in a]
   group.append(cond+[sy*m for m in evals])
  opts.append(group)
 for j in range(len(hidden)):
  u=Id[len(marks)+j]; S.append(mul(u,u)-4*C);V.append(-mul(u,u))
  evals=[side(m)*(mul(Id[k],u)+mul(u,Id[k])-mul(u,u)) for k,m in enumerate(marks)]
  branch(u,1,evals)
 for t,z,p,k in e:
  if t==1:E.append(mul(z,z)-C)
  else:V.append(-p*mul(z,z))
 # Traverse contrasts separately to keep the visible marks and gap signs.
 for t,order,invis,gaps in c.chart(w,d,q):
  if t!=2 or w.upper().index(r) in invis:continue
  z=Id[-1].copy()
  for name,x in invis.items():z[vars.index(name)]-=x
  def num(j):return sum(v is not None and path.index(v)<=path.index(j) for u,v in gaps)
  p=(-1)**num(w.upper().index(r))
  evals=[side(m)*(-1)**num(m)*(mul(Id[k],z)+mul(z,Id[k])-mul(z,z)) for k,m in enumerate(marks) if m not in invis]
  if p==1 and len(gaps)==2:
   S.append(4*C-mul(z,z))
   sy=1 if num(w.upper().index(r))==2 else -1
   S.extend(sy*m for m in evals)
  else:branch(z,p,evals)
 return S,V,E,opts

def run():
 left=cyclic()
 identities=cases=largest=0
 for i,w,d,q,r,leaves in c.get('values122'):
  left.remove((i,w,d))
  assert len(q)==len(r)==1 and q!=r and q in d and r in d
  S,V,E,opts=build(w,d,q,r)
  n=len(opts)
  remaining=set(itertools.product((0,1),repeat=n))
  for mask,cert in leaves:
   assert len(mask)==n and all(type(b)==int and b in (-1,0,1) for b in mask)
   extra=[row for m,opt in zip(mask,opts) if m>=0 for row in opt[m]]
   rows=S+V+extra+E
   block=set(itertools.product(*[(0,1) if b<0 else (b,) for b in mask]))
   assert block<=remaining
   remaining-=block
   assert cert and cert[0][0]<len(S) and gcd(*(v for j,v in cert))==1
   last=-1
   total=[0]*len(rows[0])
   for j,t in cert:
    assert type(j)==type(t)==int and last<j<len(rows) and t!=0
    assert j>=len(rows)-len(E) or t>0
    last=j
    largest=max(largest,abs(t))
    for k,h in enumerate(rows[j]):
     assert type(h)==int
     total[k]+=h*t
   assert not any(total)
  assert not remaining
  print(i,w,d,q+r,'identities',len(leaves),'sign bits',n,'assignments',2**n)
  identities+=len(leaves)
  cases+=2**n
 print('Value identities',identities,'assignments',cases,'largest multiplier',largest)
 assert len(left)==6
 print('Remaining',len(left))
 for rec in sorted(left):print(*rec)
 return left

if __name__=='__main__':run()
