"""Rebuild the core CNF and check its hinted RUP proof without a SAT solver."""
import resource
resource.setrlimit(resource.RLIMIT_AS,(27_500_000_000,27_500_000_000))
import json,sys
from pathlib import Path
from family import family
ROOT=Path(__file__).resolve().parent

def cnf_for_core(core):
 _,cells,_=family();clauses=[];next_id=270;difference={}
 for a in range(45):
  for b in range(a+1,45):
   for level in range(6):
    next_id+=1;d=next_id;difference[a,b,level]=d
    x=6*a+level+1;y=6*b+level+1
    clauses.extend([[-x,-y,-d],[x,y,-d],[x,-y,d],[-x,y,d]])
 for cid in sorted(core):
  vertices=sorted(cells[cid]);k=(len(vertices)-1).bit_length()
  for j,a in enumerate(vertices):
   for b in vertices[j+1:]:clauses.append([difference[a,b,level] for level in range(k)])
 clauses.append([-1])
 for level in range(1,6):
  for b in range(45):
   equalities=[]
   for a in range(b):
    next_id+=1;e=next_id;equalities.append(e)
    for j in range(level):clauses.append([-e,-difference[a,b,j]])
    clauses.append([e]+[difference[a,b,j] for j in range(level)])
   clauses.append([-(6*b+level+1)]+equalities)
 return next_id,clauses

def verify_trace(clauses,trace,nv):
 assert trace and trace[-1]['clause']==[]
 db=[None]+clauses;total_hints=0;total_literals=0
 for row in trace:
  C=row['clause'];hints=row['hints']
  assert isinstance(C,list) and len(C)==len(set(C))
  assert all(type(l) is int and 0<abs(l)<=nv for l in C)
  assignment={-l for l in C};assert not any(-l in assignment for l in assignment)
  assert hints
  conflict=False
  for pos,cid in enumerate(hints):
   assert type(cid) is int and 0<cid<len(db),'Future or unknown clause'
   D=db[cid];assert not any(l in assignment for l in D),'Hint already satisfied'
   rest=[l for l in D if -l not in assignment]
   assert len(rest)<=1,'Hint is not unit or conflicting'
   if not rest:
    assert pos==len(hints)-1,'Hints after conflict'
    conflict=True;break
   assignment.add(rest[0])
  assert conflict,'No unit-propagation contradiction'
  db.append(C);total_hints+=len(hints);total_literals+=len(C)
 return dict(lemmas=len(trace),hints=total_hints,lemma_literals=total_literals)

def check():
 core=json.loads((ROOT/'evidence/optimal_core.json').read_text())['core']
 assert len(core)==38 and len(set(core))==38 and 139 in core
 nv,clauses=cnf_for_core(core)
 trace=json.loads((ROOT/'proofs/core38_lrup.json').read_text())
 result=verify_trace(clauses,trace,nv);controls=0
 def reject(proof):
  nonlocal controls
  try:verify_trace(clauses,proof,nv)
  except (AssertionError,KeyError,TypeError):controls+=1
  else:raise AssertionError('Malformed proof accepted')
 reject([])
 reject([{'clause':[],'hints':[]}])
 reject([{'clause':[],'hints':[len(clauses)+1]}])
 reject([{'clause':[nv+1],'hints':[1]},{'clause':[],'hints':[1]}])
 return dict(cnf_variables=nv,cnf_clauses=len(clauses),core_cells=38,**result,negative_controls=controls,solver_used_by_verifier=False)

def main():
 if not __debug__:raise RuntimeError('Assertions must be enabled')
 if sys.argv[1:] not in ([],['--write-evidence']):raise SystemExit('Use [--write-evidence]')
 result=check();data=(json.dumps(result,sort_keys=True,indent=2)+'\n').encode();path=ROOT/'upper_results.json'
 if sys.argv[1:]:path.write_bytes(data)
 else:assert path.read_bytes()==data
 print(('WROTE' if sys.argv[1:] else 'PASS'),json.dumps(result,sort_keys=True))
if __name__=='__main__':main()
