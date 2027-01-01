import model_sat as m
from pysat.solvers import Solver
from pathlib import Path
import time,json,itertools
s=Solver(name='cadical195',bootstrap_with=m.clauses)
optional=[i for i in range(140) if i not in m.mandatory];result=[];start=time.monotonic()
for count,(a,b) in enumerate(itertools.combinations(optional,2),1):
 ids=[i for i in range(140) if i not in (a,b)]
 ok=s.solve(assumptions=[m.selectors[i] for i in ids])
 if ok:
  model=set(s.get_model());vals=[sum((m.x(v,h) in model)<<h for h in range(6)) for v in range(45)]
  bad=[i for i,c in enumerate(m.cells) if len({vals[v]%(1<<c['lower_bits']) for v in c['vertices']})!=len(c['vertices'])]
  assert bad==[a,b],(a,b,bad)
  result.append({'removed':[a,b],'labels':vals})
  Path('v312_explore/pair_repairs.json').write_text(json.dumps(result,indent=2))
 if count%100==0:print(count,'repairs',len(result),'seconds',round(time.monotonic()-start,2),flush=True)
Path('v312_explore/pair_complete.json').write_text(json.dumps({'pairs':count,'repairs':len(result),'seconds':time.monotonic()-start},indent=2))
