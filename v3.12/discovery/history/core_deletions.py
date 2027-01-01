import model_sat as m
from pysat.solvers import Solver
import json,time
from pathlib import Path
core=json.load(open('v312_explore/optimal_core.json'))['core'];s=Solver(name='cadical195',bootstrap_with=m.clauses);out=[];start=time.monotonic()
for i in core:
 if i==139:vals=json.load(open('release/one_cell.json'))['seven']['labels'];bits=7
 else:
  assert s.solve(assumptions=[m.selectors[j] for j in core if j!=i])
  z=set(s.get_model());vals=[sum((m.x(v,h) in z)<<h for h in range(6)) for v in range(45)];bits=6
 assert len(set(vals))==45
 bad=[j for j,c in enumerate(m.cells) if len({vals[v]%(1<<c['lower_bits']) for v in c['vertices']})!=len(c['vertices'])]
 assert set(bad)&set(core)=={i}
 out.append({'deleted':i,'bits':bits,'labels':vals,'violated_cells':bad})
Path('v312/evidence/core_deletions.json').write_text(json.dumps(out,indent=2)+'\n')
print('deletions',len(out),'sec',time.monotonic()-start)
