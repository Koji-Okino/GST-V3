from crosscheck121 import base,passes,get
from itertools import combinations,product
from math import comb
pool=set();old=0;total=0
for i,w in base.items():
 n=len(w);labels=sorted(set('FHIJLNO')-set(w.upper()))
 old+=4*comb(len(labels),2)*(n+1)*(n+2)
 for x,y in combinations(labels,2):
  for a,b in product([x,x.lower()],[y,y.lower()]):
   for l in range(1,n+1):
    t=w[:l]+a+w[l:]
    for r in range(1,n+2):
     u=t[:r]+b+t[r:];total+=1
     if passes(u,x+y+a.lower()+b.lower()):pool.add((i,u,x+y))
print(old,total,len(pool))
for key in ['cert','oneaxis','three_linear']:
 tab={(int(k),z) for k,arr in get(key).items() for z,q,*_ in arr if len(q)<=2}
 pool={(i,w,d) for i,w,d in pool if all((i,s) not in tab for s in [w]+[''.join(c for c in w if c.upper()!=x) for x in d])}
 print(key,len(pool))
assert sorted([w,d] for _,w,d in pool)==get('two450')
