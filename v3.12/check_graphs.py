"""Direct graph-family projection and frozen-prefix checks for 39 tables."""
import os,resource
resource.setrlimit(resource.RLIMIT_AS,(27_500_000_000,27_500_000_000))
for key in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):os.environ[key]='1'
from pathlib import Path
from collections import defaultdict,Counter
import json,sys
from family import family,profile
from finite_model import inputs,frames
from checkpoint import snapshot
ROOT=Path(__file__).resolve().parent
TIMES=tuple(range(62,116))+(135,)

def check_ring(n):
 states,cells,names=family();state_ids={v:i for i,v in enumerate(states)};cell_ids={C:i for i,C in enumerate(cells)}
 core=json.loads((ROOT/'evidence/optimal_core.json').read_text())['core']
 mandatory=json.loads((ROOT/'evidence/mandatory.json').read_text())
 rows=[dict(target='mandatory',bits=6,labels=mandatory['labels'],required=mandatory['ids'])]
 for r in json.loads((ROOT/'evidence/core_deletions.json').read_text()):
  rows.append(dict(target=str(r['deleted']),bits=r['bits'],labels=r['labels'],required=[i for i in core if i!=r['deleted']]))
 for r in rows:
  r['profile']=dict(zip(cells,profile(r['labels'],cells,r['bits'])))
  r['profile'].update({frozenset([i]):0 for i in range(45)})
  r['frozen']={i:tuple((r['labels'][i]>>h)&1 for h in range(r['bits'])) for i in range(45)}
 cases=list(inputs(n));assert len(cases)==4018
 data=frames(n,cases,TIMES);counts=Counter();observed={};by_table=Counter()
 for s in (62,63):
  saved_rows=data[s][0];descriptions={a:snapshot(a,s) for a in set(saved_rows)}
  seen=set();word_sets=defaultdict(set)
  for t in (t for t in TIMES if t>=s):
   final_rows,_,histories=data[t];groups=defaultdict(set)
   for a,b,h in zip(saved_rows,final_rows,histories):groups[b,h].add(a)
   final_descriptions={b:snapshot(b,t) for b,_ in groups}
   for (b,h),actual in groups.items():
    first=next(iter(actual));w,v=descriptions[first]
    if len(v)!=3 or v[0] is not None:continue
    assert h is not None and len(w)==4
    d=(h[0]-44)//2;assert d in range(5)
    fw,fv=final_descriptions[b];assert fw==w
    assert all(descriptions[a][0]==w and descriptions[a][1] in state_ids for a in actual)
    C=frozenset(state_ids[descriptions[a][1]] for a in actual)
    expected=frozenset(i for i,(_,aa,bb) in enumerate(states) if aa>=d and (None,None if t>=76+2*aa else aa,None if t>=98+2*bb else bb)==fv)
    assert C==expected
    if len(C)>1:
     assert C in cell_ids;seen.add(cell_ids[C]);word_sets[w].add(cell_ids[C])
    counts['projected_cell_occurrences']+=1
    for r in rows:
     q=r['profile'][C];beta=(len(C)-1).bit_length()
     if len(C)>1 and cell_ids[C] in r['required']:assert q==beta;counts['required_optimum_checks']+=1
     lookup={r['labels'][i]%(1<<q):i for i in C};assert len(lookup)==len(C)
     for a in actual:
      i=state_ids[descriptions[a][1]];prefix=r['frozen'][i][:q];residue=sum(v<<k for k,v in enumerate(prefix))
      assert lookup[residue]==i;by_table[r['target']]+=1
    counts['input_time_checks']+=len(actual)
   counts['all_input_time_comparisons']+=len(cases);counts['storage_time_pairs']+=1
  assert seen==set(range(140))
  assert all(x==set(range(140)) for x in word_sets.values())
  observed[str(s)]={'distinct_cells':len(seen),'canonical_words':len(word_sets)}
  print('completed',n,s,flush=True)
 return dict(N=n,initial_classes=len(cases),tables=len(rows),**counts,observed=observed,recoveries_by_table=dict(by_table),total_recoveries=sum(by_table.values()))

def main():
 if not __debug__:raise RuntimeError('Assertions must be enabled')
 if sys.argv[1:] not in ([],['--write-evidence']):raise SystemExit('Use [--write-evidence]')
 result=dict(times=TIMES,rings=[check_ring(n) for n in (155,156)])
 data=(json.dumps(result,sort_keys=True,indent=2)+'\n').encode();p=ROOT/'graph_results.json'
 if sys.argv[1:]:p.write_bytes(data)
 else:assert p.read_bytes()==data
 print(('WROTE' if sys.argv[1:] else 'PASS'),'graph_results.json',flush=True)
if __name__=='__main__':main()
