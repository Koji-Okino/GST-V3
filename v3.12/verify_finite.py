"""Check all finite witnesses and the exact 37-cell lower bound without SAT."""
import resource
resource.setrlimit(resource.RLIMIT_AS,(27_500_000_000,27_500_000_000))
import copy,csv,hashlib,json,sys
from pathlib import Path
from collections import Counter
from family import family,occurrences,profile,violations
ROOT=Path(__file__).resolve().parent

def normalize(edges):
 result=[]
 for E in sorted(set(edges),key=lambda v:(v.bit_count(),v)):
  if not any(E&F==F for F in result):result.append(E)
 return tuple(result)

def lower_bound(document,edges):
 assert document['budget']==16 and document['edges']==edges
 root_edges=normalize(sum(1<<v for v in E) for E in edges)
 root='16:'+','.join(map(str,root_edges));assert document['root']==root
 proof=document['proof'];seen=set();counts=Counter()
 def key(k,E):return str(k)+':'+','.join(map(str,E))
 def visit(k,E):
  name=key(k,E)
  if name in seen:return
  assert E
  row=proof[name];seen.add(name);counts[row['kind']]+=1
  if row['kind']=='packing':
   packing=row['sets'];assert len(packing)>k and len(set(packing))==len(packing)
   used=0
   for P in packing:assert P in E and P&used==0;used|=P
  else:
   assert row['kind']=='branch' and k>=0
   C=row['edge'];assert C in E
   vertices=[v for v in range(140) if C>>v&1]
   assert [v for v,_ in row['children']]==vertices
   for v,child in row['children']:
    sub=normalize(F for F in E if not(F>>v&1))
    assert child==key(k-1,sub);visit(k-1,sub)
 visit(16,root_edges);assert seen==set(proof)
 return dict(nodes=len(seen),**counts)

def check():
 states,cells,names=family();assert len(states)==45 and len(cells)==140
 upstream=json.loads((ROOT/'upstream/classification.json').read_text())
 assert upstream['states']==[list(x) for x in states]
 for i,r in enumerate(upstream['cells']):assert r['id']==i and r['vertices']==sorted(cells[i]) and r['name']==names[i]
 I=[r['id'] for r in upstream['cells'] if r['six_status']=='possible']+[139]
 assert len(I)==len(set(I))==21
 X=frozenset(range(45));assert cells[139]==X
 witnesses=[]
 for r in upstream['cells']:
  if r['id'] in I and r['id']!=139:
   assert violations(r['labels'],cells,6)==[r['id']]
   witnesses.append((r['labels'],6))
 seven=json.loads((ROOT/'upstream/one_cell.json').read_text())['seven']['labels']
 assert violations(seven,cells,7)==[139];witnesses.append((seven,7))
 compatible=json.loads((ROOT/'evidence/mandatory.json').read_text())
 assert compatible['ids']==I
 assert not set(violations(compatible['labels'],cells,6))&set(I)
 witnesses.append((compatible['labels'],6))
 core=json.loads((ROOT/'evidence/optimal_core.json').read_text())['core']
 assert len(core)==len(set(core))==38 and set(I)<=set(core)
 pairs=json.loads((ROOT/'evidence/pair_repairs.json').read_text())
 extra=json.loads((ROOT/'evidence/mincore_witnesses.json').read_text())
 edges=[]
 for r in pairs+extra:
  bad=violations(r['labels'],cells,6)
  assert bad==r['removed'] and not(set(bad)&set(I)) and bad
  edges.append(bad);witnesses.append((r['labels'],6))
 assert len(pairs)==17 and len(extra)==25
 for r in pairs:assert len(r['removed'])==2
 lower=json.loads((ROOT/'evidence/lower_bound.json').read_text())
 lower_stats=lower_bound(lower,edges)
 deletions=json.loads((ROOT/'evidence/core_deletions.json').read_text())
 assert [r['deleted'] for r in deletions]==core
 for r in deletions:
  bad=violations(r['labels'],cells,r['bits'])
  assert bad==r['violated_cells'] and set(bad)&set(core)=={r['deleted']}
  witnesses.append((r['labels'],r['bits']))
 occ=occurrences(states);assert len(occ)==1760
 assert {r[-1] for r in occ}==set(cells)
 occurrence_checks=0
 for vals,bits in witnesses:
  prof=profile(vals,cells,bits);lookup=dict(zip(cells,prof))
  for _,_,_,_,C in occ:
   q=lookup[C];assert len({vals[v]%(1<<q) for v in C})==len(C)
   if q:assert len({vals[v]%(1<<(q-1)) for v in C})<len(C)
   occurrence_checks+=1
 sources=list(csv.DictReader((ROOT/'SOURCES.csv').open()))
 for r in sources:assert hashlib.sha256((ROOT/r['member']).read_bytes()).hexdigest()==r['member_sha256']
 controls=0
 def rejects(f):
  nonlocal controls
  try:f()
  except (AssertionError,KeyError,ValueError,StopIteration):controls+=1
  else:raise AssertionError('Malformed evidence accepted')
 vals=compatible['labels'].copy();vals[1]=vals[0];rejects(lambda:profile(vals,cells,6))
 vals=compatible['labels'].copy();vals[0]=64;rejects(lambda:profile(vals,cells,6))
 bad=copy.deepcopy(lower);bad['budget']=17;rejects(lambda:lower_bound(bad,edges))
 bad=copy.deepcopy(lower);bad['proof'][bad['root']]['children'].pop();rejects(lambda:lower_bound(bad,edges))
 bad=copy.deepcopy(lower);leaf=next(r for r in bad['proof'].values() if r['kind']=='packing');leaf['sets']=[leaf['sets'][0]]*len(leaf['sets']);rejects(lambda:lower_bound(bad,edges))
 return dict(states=45,cells=140,mandatory=21,core_size=38,fixed_six_minimum=37,all_lengths_at_least_seven_minimum=38,core_ids=core,core_beta_counts=dict(Counter((len(cells[i])-1).bit_length() for i in core)),lower_correction_witnesses=42,lower_bound=lower_stats,one_deletion_witnesses=38,all_profile_tables=len(witnesses),cell_profile_checks=len(witnesses)*140,integer_horizon_checks=occurrence_checks,sources_checked=len(sources),negative_controls=controls)

def main():
 if not __debug__:raise RuntimeError('Assertions must be enabled')
 if sys.argv[1:] not in ([],['--write-evidence']):raise SystemExit('Use [--write-evidence]')
 result=check();data=(json.dumps(result,sort_keys=True,indent=2)+'\n').encode();p=ROOT/'finite_results.json'
 if sys.argv[1:]:p.write_bytes(data)
 else:assert p.read_bytes()==data
 print(('WROTE' if sys.argv[1:] else 'PASS'),json.dumps(result,sort_keys=True))
if __name__=='__main__':main()
