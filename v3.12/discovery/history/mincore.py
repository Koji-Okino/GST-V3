import model_sat as m
from pysat.solvers import Solver
from pysat.examples.hitman import Hitman
import json,time
from pathlib import Path
s=Solver(name='cadical195',bootstrap_with=m.clauses)
seed=[[i] for i in m.mandatory]+[r['removed'] for r in json.load(open('v312_explore/pair_repairs.json'))]
ht=Hitman(bootstrap_with=seed,htype='sorted')
rows=[];start=time.monotonic()
def solve(ids):return s.solve(assumptions=[m.selectors[i] for i in sorted(ids)])
def model():
 z=set(s.get_model());v=[sum((m.x(a,h) in z)<<h for h in range(6)) for a in range(45)]
 good={i for i,c in enumerate(m.cells) if len({v[a]%(1<<c['lower_bits']) for a in c['vertices']})==len(c['vertices'])}
 return v,good
for step in range(2000):
 candidate=set(ht.get()); t=time.monotonic();ok=solve(candidate)
 if not ok:
  Path('v312_explore/optimal_core.json').write_text(json.dumps({'core':sorted(candidate),'iterations':step,'seconds':time.monotonic()-start},indent=2)); print('OPTIMUM',len(candidate),sorted(candidate),flush=True);break
 vals,good=model(); assert candidate<=good
 for i in range(140):
  if i not in good and solve(good|{i}):vals,good=model()
 bad=sorted(set(range(140))-good);assert bad
 ht.hit(bad)
 rows.append({'removed':bad,'labels':vals});Path('v312_explore/mincore_witnesses.json').write_text(json.dumps(rows,indent=2))
 print('step',step,'lower',len(candidate),'mcs',len(bad),'elapsed',round(time.monotonic()-start,2),flush=True)
