from basics import *
from pysat.solvers import Solver
from itertools import combinations
class Eq:
 def __init__(self,required,other,sol='cadical195'):
    self.req=required;self.other=other
    self.eq=e={}; self.clauses=db=[]
    pairs=list(combinations(range(45),2))
    due=dict.fromkeys(pairs,6)
    for c in required:
        for p in combinations(sorted(CELLS[c]),2):due[p]=min(due[p],(len(CELLS[c])-1).bit_length())
    for h in range(1,7):
       for p in pairs:
          if due[p]>h:
            e[h,p]=len(e)+1
            if h>1:db.append([-e[h,p],e[h-1,p]])
       for t in combinations(range(45),3):
          pp=list(combinations(t,2))
          if any(due[p]<h for p in pp):continue
          now=[e[h,p] for p in pp if due[p]>h];par=[-e[h-1,p] for p in pp[:2]] if h>1 else []
          db.append(par+now)
          if len(now)==3:
            for j in range(3):db.append([now[j],-now[(j+1)%3],-now[(j+2)%3]])
          if len(now)==2:db.append([-v for v in now])
    self.g=g={}
    for c in sorted(other):
        h=(len(CELLS[c])-1).bit_length()
        coll=[e[h,p] for p in combinations(sorted(CELLS[c]),2) if (h,p) in e]
        g[c]=len(e)+len(g)+1
        db.extend([[-g[c],-v] for v in coll])
        db.append([g[c]]+coll)
    self.s=Solver(name=sol,bootstrap_with=db)
 def solve(self,t=set(),bad=set()):
    if not self.s.solve(assumptions=[self.g[c] for c in sorted(t-self.req)]+[-self.g[c] for c in sorted(bad)]):return None
    vals=set(self.s.get_model())
    return {c for c in self.g if self.g[c] not in vals}
 def labels(self):
    vals=set(self.s.get_model());bits=[0]*45
    for h in range(1,7):
        start={}
        for j in range(45):
            i=start.setdefault(bits[j],j)
            if i!=j and self.eq.get((h,(i,j)),0) not in vals:bits[j]+=1<<(h-1)
    return bits
if __name__=='__main__':
 from time import monotonic
 t=monotonic()
 q=Eq(I,ALL-I)
 for a in (U-{62,17}|{34},U-{62,3,16,18,101,110}|{34},U-{62}|{34}):
    print(sorted(a-I), q.solve(a),monotonic()-t,flush=True)
