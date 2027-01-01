"""Regenerate one of the two RUP certificates using a fresh directory."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
from formulas import BUILD,dimacs,ROOT,sha
from verify_proof import verify_trace
import json,subprocess,time,pysat
from pysat.solvers import Solver

def make(name,dest):
    t=time.monotonic()
    dest.mkdir(exist_ok=False)
    n,db=BUILD[name]()
    raw=dimacs(n,db)
    f=dest/(name+'.cnf')
    f.write_bytes(raw)
    print('CNF',name,n,len(db),sha(raw),flush=True)
    with Solver(name='cadical195',bootstrap_with=db,with_proof=True) as s:
        s.configure({'elim':0,'probe':0,'subsume':0,'vivify':0,'sweep':0,'decompose':0})
        if s.solve() is not False:
            raise RuntimeError('Counterexample found')
        trace=s.get_proof()
        print('UNSAT',s.accum_stats(),len(trace),flush=True)
    drup=dest/'raw.drup'
    drup.write_text('\n'.join(trace)+'\n')
    exe=dest/'convert'
    subprocess.run(['g++','-std=c++17','-O3',str(ROOT/'previous/discovery/rup_hints.cpp'),'-o',str(exe)],check=True)
    target=dest/(name+'.json')
    subprocess.run([str(exe),str(f),str(drup),str(target)],check=True)
    stats=verify_trace(db,json.loads(target.read_bytes()),n)
    report=dict(name=name,backend='cadical195',pysat=pysat.__version__,variables=n,clauses=len(db),
                raw_lines=len(trace),cnf_sha256=sha(raw),proof_sha256=sha(target.read_bytes()),
                seconds=round(time.monotonic()-t,3),**stats)
    (dest/'run.json').write_text(json.dumps(report,indent=2)+'\n')
    print('PASS',report)
if __name__=='__main__':
    make(sys.argv[1],Path(sys.argv[2]).resolve())
