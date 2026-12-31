"""Optional second search for the 33 specified violation sets. Write to stdout."""
import sys,json
from pathlib import Path
base=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(base/'parent/code'))
from find_patterns import Eq,violations,cells,old
records=json.loads((base/'examples/records.json').read_text())
eq=Eq(old.I,old.ALL-old.I)
fresh=[]
for r in records:
    v=set(r['failures'])
    assert eq.solve(old.ALL-v,v)==v
    lab=eq.labels()
    assert set(violations(lab,cells,6))==v
    assert [j for j,w in enumerate(old.V) if w<=v]==r['ids']
    fresh.append(dict(ids=r['ids'],failures=sorted(v),labels=lab))
assert len(fresh)==33
print(json.dumps(fresh,indent=2))
