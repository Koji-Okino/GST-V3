"""Optional regeneration of the exclusion certificate, in a fresh folder."""
from pathlib import Path
import sys,time,subprocess,hashlib,json
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'code'))
from exclusion import build,dimacs,root,verify_trace
from pysat.solvers import Solver
import pysat
def main(out):
    out.mkdir(exist_ok=False)
    n,db=build()
    cnf,drup,proof,exe=[out/k for k in ['counter.cnf','replay.drup','exclusions.json','hints']]
    cnf.write_bytes(dimacs(n,db))
    start=time.monotonic()
    with Solver(name='cadical195',bootstrap_with=db,with_proof=True) as s:
        s.configure({'elim':0,'probe':0,'subsume':0,'vivify':0,'sweep':0,'decompose':0})
        assert s.solve() is False
        raw=s.get_proof()
        print('UNSAT',len(raw),'raw lines',s.accum_stats(),flush=True)
    drup.write_text('\n'.join(raw)+'\n')
    subprocess.run(['g++','-std=c++17','-O3',str(root/'parent/previous/previous/discovery/rup_hints.cpp'),'-o',str(exe)],check=True)
    subprocess.run([str(exe),str(cnf),str(drup),str(proof)],check=True)
    stats=verify_trace(db,json.loads(proof.read_bytes()),n)
    sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
    obj=dict(pysat=pysat.__version__,solver='cadical195',seconds=round(time.monotonic()-start,3),
             variables=n,clauses=len(db),raw_lines=len(raw),cnf_sha256=sha(cnf),proof_sha256=sha(proof),**stats)
    (out/'generation.json').write_text(json.dumps(obj,indent=2)+'\n')
    print(obj)
if __name__=='__main__':main(Path(sys.argv[1]).resolve())
