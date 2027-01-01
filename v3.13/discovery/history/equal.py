from enumhits import *
import itertools,time,sys
from pysat.solvers import Solver
D=json.load(open('release/upstream/classification.json'))['cells']
def setup(C,extra):
 T=list(itertools.combinations(range(45),3))
 pairs=list(itertools.combinations(range(45),2))
 limit=dict.fromkeys(pairs,6)
 for c in sorted(C):
  k=D[c]['lower_bits']
  for p in itertools.combinations(D[c]['vertices'],2):limit[p]=min(k,limit[p])
 eq={};cnf=[]
 for h in range(1,7):
  for p in pairs:
   if limit[p]>h:
    eq[h,p]=len(eq)+1
    if h>1:cnf.append([-eq[h,p],eq[h-1,p]])
  for a,b,c in T:
   uv=[(a,b),(a,c),(b,c)]
   if any(limit[p]<h for p in uv):continue
   y=[eq[h,p] for p in uv if limit[p]>h]
   cnf.append(([-eq[h-1,p] for p in uv[:2]] if h>1 else [])+y)
   if len(y)==3:
    for j in range(3):cnf.append([y[j],-y[(j+1)%3],-y[(j+2)%3]])
   elif len(y)==2:cnf.append([-v for v in y])
 sels={i:len(eq)+1+idx for idx,i in enumerate(sorted(extra))}
 for c,s in sels.items():
  for p in itertools.combinations(D[c]['vertices'],2):
   h=D[c]['lower_bits']
   if h<limit[p]:cnf.append([-s,-eq[h,p]])
 return eq,sels,cnf
def model(s,eq):
 m=set(s.get_model());v=[0]*45
 for i in range(45):
  for j in range(1,7):
   if any(v[k]%(1<<(j-1))==v[i] and eq.get((j,(k,i)),0) not in m and not (v[k] & (1<<(j-1))) for k in range(i)):v[i]|=1<<(j-1)
 good={i for i,c in enumerate(D) if len({v[a]%(1<<c['lower_bits']) for a in c['vertices']})==len(c['vertices'])}
 return v,good
if __name__=='__main__':
 t=time.monotonic()
 P=enum([w['removed'] for w in W])
 ws=json.load(open('explor/ws.json'))
 for w in ws:P={a for a in P if set(w['removed'])&a}
 common=set.intersection(set.union(set(),*P),*P)
 U=set.union(set(),*P)-common
 eq,sels,cnf=setup(I|common,U)
 print(len(P),len(cnf),len(eq),common,U,flush=True)
 s=Solver(name='cadical195',bootstrap_with=cnf)
 def solve(a):return s.solve(assumptions=[sels[i] for i in sorted(a&U)])
 uns=[]
 for j,a in enumerate(sorted(P,key=lambda p:sorted(p))):
  if any(not set(w['removed'])&a for w in ws):continue
  if solve(a):
   v,g=model(s,eq);assert (I|a)<=g and len(set(v))==45,(v,a-g,I-g)
   for i in sorted(U):
    if i not in g and solve((g&U)|{i}):v,g=model(s,eq);assert (I|a)<=g and len(set(v))==45
   ws.append(dict(labels=v,removed=sorted(set(range(140))-g)))
   Path('explor/ews.json').write_text(json.dumps(ws))
   print(j,len(uns),'S',sorted(U-g),round(time.monotonic()-t,3),flush=True)
  else:
   uns.append(sorted(a))
   Path('explor/euns.json').write_text(json.dumps(uns))
   if len(uns)%25==1:print(j,len(uns),'U',round(time.monotonic()-t,3),flush=True)
 print('done',len(uns),len(ws),time.monotonic()-t,flush=True)
