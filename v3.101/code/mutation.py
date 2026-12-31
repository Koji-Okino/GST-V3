"""Perturb the integer records and require rejection by both checkers."""
import limit
import copy
import json
from pathlib import Path
import residual
import second

DATA=Path(__file__).resolve().parents[1]/"data"
rows=[s.split() for s in (DATA/"survivors.txt").read_text(encoding='ascii').splitlines()]
src=[json.loads(s) for s in (DATA/"residual.jsonl").read_text(encoding='ascii').splitlines()]
for test in [residual.verify,second.verify]:
    assert test(rows,src)[0]==[1,6,33,75]
    count=0
    for n in range(2):
        for category in ('m','h','r','der','four','hypothesis','orbit','comparison'):
            records=copy.deepcopy(src)
            rec=records[n]
            if category=='orbit':
                rec[3].pop()
            elif category=='comparison':
                u,v=rec[7][0][:2]
                rec[7][0][:2]=v,u
            else:
                if category=='hypothesis':
                    item=rec[-1]
                elif category=='four':
                    item=next(e for e in rec[6] if e[0]!='der')
                elif category=='der':
                    item=next(e for e in rec[6] if e[0]=='der')
                else:
                    item=next(e for e in rec[5] if e[0]==category)
                item[-1] += 1 if item[-1]>0 else -1
            try:
                test(rows,records)
            except (AssertionError,ValueError):
                count+=1
            else:
                raise AssertionError((test.__module__,n,category))
    assert count==16
    print(test.__module__, 'accepted the original records and rejected all 16 altered inputs.')
