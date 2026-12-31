"""Exact proof trees. Run with Python 3.10 or later, assertions enabled."""
from cuts import *
from mirror import reflection
from math import comb
def check(i,T,stats):
 r,w,d=orders[i]
 s,e,h=base(w,d)
 c=list(cuts(w,d))
 size=len(c)
 ng=sum(1 for _ in groups(w,d))
 assert size==ng+3*sum(x not in w.upper() for x in quadratic)*comb(len(w),3)
 def visit(t,path):
  assert type(t)==list and len(t) in (1,3)
  if len(t)==3:
   k,l,r=t
   assert type(k)==int and 0<=k<15*size
   if k>=size and len(c)==size:c.extend(stronger(w,d))
   if k>=5*size and len(c)==5*size:c.extend(fine(w,d))
   j=k if k<size else (k-size)//4 if k<5*size else (k-5*size)//10
   stats['mark' if j<comb(len(w),4) else 'residual' if j<ng else 'complex']+=1
   stats['half' if k<size else 'third/quarter' if k<5*size else 'fine']+=1
   visit(l,path+[c[k][0]])
   visit(r,path+[c[k][1]])
   return
  rows=s+e+h+path
  last=-1;total=Counter();positive=False
  for j,v in t[0]:
   assert type(j)==type(v)==int and last<j<len(rows) and v
   assert v>0 or len(s)<=j<len(s)+len(e)
   positive |= j<len(s)
   for a,b in rows[j].items():total[a]+=v*b
   last=j
   stats['weights']+=1
   stats['max']=max(stats['max'],abs(v))
  assert positive and not any(total.values())
  stats['leaves']+=1
  stats['depth']=max(stats['depth'],len(path))
 visit(T,[])
def run():
 assert 2**485>3**306 and 3**665>2**1054
 assert len(orders)==83 and len(set(map(tuple,orders)))==83
 stats=Counter()
 trees=json.loads((root/'data/trees124.json').read_text())
 dead=set()
 for i,T in trees:
  assert type(i)==int and 0<=i<83 and i not in dead
  check(i,T,stats);dead.add(i)
 print('Direct trees',len(dead),'single leaves',sum(len(t)==1 for _,t in trees))
 print('Statistics',sorted(stats.items()))
 assert stats['leaves']==len(dead)+stats['half']+stats['third/quarter']+stats['fine']
 for i in sorted(dead.copy()):
  r,w,d=orders[i]
  if r==2:
   j=orders.index([2,*reflection(w,d)])
   if j not in dead:print('Reflection',i,j);dead.add(j)
 left=[row for i,row in enumerate(orders) if i not in dead]
 print('Remaining',len(left),'rows',sorted(Counter(r for r,w,d in left).items()))
 print('Pairs',sorted(Counter(d for r,w,d in left).items()))
 assert left==json.loads((root/'data/remaining124.json').read_text())
if __name__=='__main__':run()
