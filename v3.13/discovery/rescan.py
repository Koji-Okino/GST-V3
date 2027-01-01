"""Replay the second discovery stage from the first three additional records."""
import resource
resource.setrlimit(resource.RLIMIT_AS,(27_500_000_000,27_500_000_000))
import sys,time,json
from pathlib import Path
from encode import ROOT,D,setup,read
sys.path.insert(0,str(ROOT))
from verify_cover import enumerate_hits
from pysat.solvers import Solver
def model(s,eq):
 m=set(s.get_model());v=[0]*45
 for i in range(45):
  for j in range(1,7):
   if any(v[k]%(1<<(j-1))==v[i] and eq.get((j,(k,i)),0) not in m and not (v[k] & (1<<(j-1))) for k in range(i)):v[i]|=1<<(j-1)
 good={i for i,c in enumerate(D) if len({v[a]%(1<<c['lower_bits']) for a in c['vertices']})==len(c['vertices'])}
 return v,good
if __name__=='__main__':
 t=time.monotonic()
 if not __debug__:raise RuntimeError('Enable assertions')
 out=Path(sys.argv[1]).resolve()
 out.mkdir(exist_ok=False)
 W=read('upstream/pair_repairs.json')+read('upstream/mincore_witnesses.json')
 I=set(read('upstream/mandatory.json')['ids'])
 P,_=enumerate_hits([w['removed'] for w in W],17)
 ws=read('evidence/new_tables.json')[:3]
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
   (out/'new_tables.json').write_text(json.dumps(ws))
   print(j,len(uns),'S',sorted(U-g),round(time.monotonic()-t,3),flush=True)
  else:
   uns.append(sorted(a))
   (out/'extensions.json').write_text(json.dumps(uns))
   if len(uns)%25==1:print(j,len(uns),'U',round(time.monotonic()-t,3),flush=True)
 print('done',len(uns),len(ws),time.monotonic()-t,flush=True)
 assert uns==read('evidence/extensions.json')
 print('same tables',ws==read('evidence/new_tables.json'),'same survivors',True)
