import model_sat as m
from pysat.solvers import Solver
import random,time,json
from pathlib import Path
s=Solver(name='cadical195',bootstrap_with=m.clauses)
result=[]
for seed in range(10):
 ids=list(range(140));order=[i for i in ids if i not in m.mandatory];random.Random(seed).shuffle(order)
 t=time.monotonic()
 for i in order:
  cand=[j for j in ids if j!=i]
  if not s.solve(assumptions=[m.selectors[j] for j in cand]):ids=cand
 assert not s.solve(assumptions=[m.selectors[j] for j in ids])
 result.append(ids);Path('v312_explore/cores.json').write_text(json.dumps(result,indent=2))
 print(seed,len(ids),round(time.monotonic()-t,3),ids,flush=True)
