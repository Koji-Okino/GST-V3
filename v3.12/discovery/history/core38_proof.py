import resource
resource.setrlimit(resource.RLIMIT_AS,(27_500_000_000,27_500_000_000))
from pathlib import Path
import json,time
from pysat.solvers import Solver
from direct_cnf import encode
from rup_trace import HintBuilder,check
D=json.load(open('release/classification.json'));ids=json.load(open('v312_explore/optimal_core.json'))['core'];nv,cnf=encode(D['states'],D['cells'],ids)
Path('v312_explore/core38_cnf.json').write_text(json.dumps(cnf,separators=(',',':')))
start=time.monotonic()
s=Solver(name='cadical195',bootstrap_with=cnf,with_proof=True)
s.configure({'elim':0,'probe':0,'subsume':0,'vivify':0,'sweep':0,'decompose':0})
print('cnf',nv,len(cnf),flush=True)
assert s.solve()==False
proof=s.get_proof();Path('v312_explore/core38.drup').write_text('\n'.join(proof)+'\n');print('proof',len(proof),round(time.monotonic()-start,2),flush=True)
b=HintBuilder(cnf,nv);trace=[]
for line in proof:
 if line.startswith('d '):continue
 clause=list(map(int,line.split()))[:-1]
 hints=b.hints(clause);trace.append({'clause':clause,'hints':hints});b.add(clause)
 if len(trace)%2000==0:print('hints',len(trace),round(time.monotonic()-start,2),flush=True)
Path('v312_explore/core38_lrup.json').write_text(json.dumps(trace,separators=(',',':')))
print('VERIFIED',check(cnf,trace),round(time.monotonic()-start,2),flush=True)
