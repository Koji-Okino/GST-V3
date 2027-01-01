"""Check the specific collision and two-label-swap statements in the proofs."""
import json
import resource
from collections import defaultdict
from pathlib import Path
resource.setrlimit(resource.RLIMIT_AS,(27_500_000_000,27_500_000_000))
ROOT=Path(__file__).resolve().parents[1]
data=json.loads((ROOT/'one_cell.json').read_text())
states=[tuple(s) for s in data['saved']]
six=data['six']['labels'];seven=data['seven']['labels']
old=json.loads((ROOT/'v39_short_reads.json').read_text())['labels']
groups=defaultdict(list)
for state,value in zip(states,six):
    if 2<=state[1]<=state[2]<=6:
        groups[value%16].append(state)
assert len(groups)==14
assert [v for v in groups.values() if len(v)>1]==[[(None,2,3),(None,6,6)]]
changes=[(s,a,b) for s,a,b in zip(states,old,seven) if a!=b]
assert changes==[((None,1,8),33,65),((None,3,7),65,33)]
assert sorted(old)==sorted(seven) and [v%32 for v in old]==[v%32 for v in seven]
counts={}
for name,predicate in [('T_7,0',lambda a,b:b<=7),('T_8,1',lambda a,b:a>=1),('X',lambda a,b:True)]:
    ids=[i for i,(_,a,b) in enumerate(states) if predicate(a,b)]
    counts[name]=[len({values[i]%64 for i in ids}) for values in (old,seven)]
assert counts=={'T_7,0':[35,36],'T_8,1':[36,36],'X':[43,43]}
result=dict(six_exception_distinct_four_bit_prefixes=14,
            six_exception_collision=[[None,2,3],[None,6,6]],
            seven_label_changes=changes,old_and_new_six_bit_prefix_counts=counts)
(ROOT/'reproduction/proof_details.json').write_text(json.dumps(result,indent=2)+'\n')
print('PASS',json.dumps(result,sort_keys=True))
