"""Produce/check unit-propagation hints; ignores DRUP deletion records."""
from collections import defaultdict
class HintBuilder:
 def __init__(self,clauses,nv):
  self.clauses=[None];self.watch=defaultdict(list);self.pos=[None];self.units=[];self.nv=nv
  for c in clauses:self.add(c)
 def add(self,c):
  c=list(dict.fromkeys(c));i=len(self.clauses);self.clauses.append(c)
  self.pos.append([0,min(1,len(c)-1)])
  if len(c)<2:self.units.append(i)
  else:
   self.watch[c[0]].append(i);self.watch[c[1]].append(i)
  return i
 def hints(self,c):
  val=[0]*(self.nv+1);trail=[];hints=[]
  def assign(lit):
   v=abs(lit);t=1 if lit>0 else -1
   if val[v]==-t:return False
   if val[v]==0:val[v]=t;trail.append(lit)
   return True
  def value(lit):return val[abs(lit)]*(1 if lit>0 else -1)
  for lit in c:
   if not assign(-lit):return []
  for i in self.units:
   d=self.clauses[i]
   if not d:return hints+[i]
   if value(d[0])==1:continue
   hints.append(i)
   if not assign(d[0]):return hints
  q=0
  while q<len(trail):
   false=-trail[q];q+=1;watch=self.watch[false];j=0
   while j<len(watch):
    ci=watch[j];d=self.clauses[ci];pos=self.pos[ci]
    slot=0 if d[pos[0]]==false else 1;other=pos[1-slot]
    assert d[pos[slot]]==false
    if value(d[other])==1:j+=1;continue
    replacement=next((k for k,l in enumerate(d) if k!=other and k!=pos[slot] and value(l)!=-1),None)
    if replacement is not None:
     pos[slot]=replacement;watch[j]=watch[-1];watch.pop();self.watch[d[replacement]].append(ci);continue
    hints.append(ci)
    if not assign(d[other]):return hints
    j+=1
  raise ValueError('Not RUP: '+str(c))

def check(clauses,trace):
 db=[None]+[list(dict.fromkeys(c)) for c in clauses]
 for record in trace:
  c=record['clause'];val={-lit for lit in c};assert not any(l in val and -l in val for l in val)
  conflict=False
  for ci in record['hints']:
   assert 0<ci<len(db)
   d=db[ci];assert not any(l in val for l in d)
   undecided=[l for l in d if -l not in val]
   assert len(undecided)<=1
   if not undecided:conflict=True;break
   val.add(undecided[0])
  assert conflict
  db.append(c)
 assert db[-1]==[]
 return len(trace)
