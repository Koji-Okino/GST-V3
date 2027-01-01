"""Optional SAT-based regeneration; writes only to a newly created directory."""
import resource
resource.setrlimit(resource.RLIMIT_AS,(27_500_000_000,27_500_000_000))
import argparse,hashlib,json,subprocess,sys,time
from pathlib import Path
ROOT=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(ROOT))
from encode_cnf import encode

def main():
 if not __debug__:raise RuntimeError('Assertions must be enabled')
 ap=argparse.ArgumentParser();ap.add_argument('--output',required=True);args=ap.parse_args()
 out=Path(args.output).resolve();out.mkdir(parents=True,exist_ok=False)
 import pysat
 from pysat.solvers import Solver
 document=json.loads((ROOT/'upstream/classification.json').read_text())
 core=json.loads((ROOT/'evidence/optimal_core.json').read_text())['core']
 nv,cnf=encode(document['states'],document['cells'],core)
 (out/'core38.cnf').write_text(f'p cnf {nv} {len(cnf)}\n'+''.join(' '.join(map(str,C))+' 0\n' for C in cnf))
 start=time.monotonic()
 with Solver(name='cadical195',bootstrap_with=cnf,with_proof=True) as solver:
  solver.configure({'elim':0,'probe':0,'subsume':0,'vivify':0,'sweep':0,'decompose':0})
  assert solver.solve() is False
  raw=solver.get_proof();(out/'core38.drup').write_text('\n'.join(raw)+'\n')
 print('generated raw proof',len(raw),'lines',flush=True)
 exe=out/'rup_hints'
 subprocess.run(['g++','-O3','-std=c++17',str(ROOT/'discovery/rup_hints.cpp'),'-o',str(exe)],check=True)
 subprocess.run([str(exe),str(out/'core38.cnf'),str(out/'core38.drup'),str(out/'core38_lrup.json')],check=True)
 from verify_upper import cnf_for_core,verify_trace
 nv2,cnf2=cnf_for_core(core);assert nv2==nv and cnf2==cnf
 proof=json.loads((out/'core38_lrup.json').read_text());checked=verify_trace(cnf2,proof,nv2)
 digest=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
 result=dict(pysat=pysat.__version__,backend='cadical195',cnf_variables=nv,cnf_clauses=len(cnf),raw_proof_lines=len(raw),**checked,seconds=round(time.monotonic()-start,3),proof_sha256=digest(out/'core38_lrup.json'),delivered_sha256=digest(ROOT/'proofs/core38_lrup.json'))
 result['matches_delivered_bytes']=result['proof_sha256']==result['delivered_sha256']
 (out/'regeneration.json').write_text(json.dumps(result,indent=2)+'\n')
 print('PASS',json.dumps(result,sort_keys=True),flush=True)
if __name__=='__main__':main()
