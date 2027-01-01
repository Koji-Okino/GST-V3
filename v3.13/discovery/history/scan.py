from enumhits import *
import model_sat as m
from pysat.solvers import Solver
import time
t=time.monotonic()
s=Solver(name='cadical195',bootstrap_with=m.clauses)
def solve(ids):return s.solve(assumptions=[m.selectors[i] for i in sorted(ids|I)])
def model():
 z=set(s.get_model());v=[sum((m.x(a,h) in z)<<h for h in range(6)) for a in range(45)]
 good={i for i,c in enumerate(m.cells) if len({v[a]%(1<<c['lower_bits']) for a in c['vertices']})==len(c['vertices'])}
 return v,good
P=enum([w['removed'] for w in W]);U=set.union(set(),*P)
j=0;uns=[];ws=[]
while P:
 j+=1
 cnt=Counter(v for a in P for v in a)
 a=max(P,key=lambda x:(sum(cnt[v] for v in x),sorted(x)))
 if not solve(a):
  uns.append(sorted(a));P.remove(a)
  if len(uns)<15 or j%10==0:print(j,len(P),round(time.monotonic()-t,3),'U',len(uns),sorted(a),flush=True)
  Path('explor/uns.json').write_text(json.dumps(uns))
 else:
  v,g=model();assert a<=g
  for i in sorted(U,key=lambda i:-cnt[i]):
   if i not in g and cnt[i] and solve((g&U)|{i}):v,g=model()
  L=len(P);P={x for x in P if not x<=g}
  print(j,len(P),round(time.monotonic()-t,3),'S',L-len(P),'bad',sorted(U-g),flush=True)
  ws.append(dict(labels=v,removed=sorted(set(range(140))-g)))
  Path('explor/ws.json').write_text(json.dumps(ws))
print('DONE',len(uns),len(ws),flush=True)
