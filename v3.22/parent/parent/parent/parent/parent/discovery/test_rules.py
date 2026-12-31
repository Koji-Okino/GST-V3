"""Optional incremental solver check of the 37 prescribed success/failure pairs."""
import sys,json
from pathlib import Path
base=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(base/'parent/code'))
from find_patterns import Eq,old
eq=Eq(old.I,old.ALL-old.I)
d=json.loads((base/'data/exclusions.json').read_text())
count=0
for group,cases in d.items():
    for w,r in cases:
        assert eq.solve(set(r),set(w)) is None
        count+=1
    print(group,len(cases),'UNSAT',flush=True)
assert count==37
