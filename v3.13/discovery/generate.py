import resource
resource.setrlimit(resource.RLIMIT_AS,(27500000000,27500000000))
import sys,hashlib,json,subprocess,time
from pathlib import Path
from encode import encode,ROOT
import pysat
from pysat.solvers import Solver
assert __debug__
out=Path(sys.argv[1]).resolve()
out.mkdir(exist_ok=False)
n,clauses=encode()
print('CNF',n,len(clauses),pysat.__version__,flush=True)
(out/'union.cnf').write_text(f'p cnf {n} {len(clauses)}\n'+''.join(' '.join(map(str,c))+' 0\n' for c in clauses))
t=time.monotonic()
with Solver(name='cadical195',bootstrap_with=clauses,with_proof=True) as s:
 s.configure({'elim':0,'probe':0,'subsume':0,'vivify':0,'sweep':0,'decompose':0})
 assert s.solve() is False
 raw=s.get_proof()
 print('UNSAT raw lines',len(raw),s.accum_stats(),'seconds',time.monotonic()-t,flush=True)
 (out/'union.drup').write_text('\n'.join(raw)+'\n')
exe=out/'convert'
subprocess.run(['g++','-std=c++17','-O3',str(ROOT/'discovery/rup_hints.cpp'),'-o',str(exe)],check=True)
subprocess.run([str(exe),str(out/'union.cnf'),str(out/'union.drup'),str(out/'union_lrup.json')],check=True)
sys.path.insert(0,str(ROOT))
from verify_union import build,verify_trace
n2,db,stats=build()
assert n2==n and clauses==db
checked=verify_trace(db,json.loads((out/'union_lrup.json').read_text()),n2)
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
result=dict(pysat=pysat.__version__,backend='cadical195',seconds=round(time.monotonic()-t,3),variables=n,clauses=len(db),raw_lines=len(raw),cnf_sha256=sha(out/'union.cnf'),proof_sha256=sha(out/'union_lrup.json'),matches_supplied=sha(out/'union_lrup.json')==sha(ROOT/'proofs/union_lrup.json'),**checked)
(out/'regeneration.json').write_text(json.dumps(result,indent=2)+'\n')
print('PASS',result)
