"""Rebuild the four primary data files in memory from the preserved search."""
from pathlib import Path
import sys
here=Path(__file__).resolve().parent
sys.path.insert(0,str(here/'history'))
from rect import *
from groups import *
def write(name,value):
    assert (here.parent/'data'/name).read_bytes()==(json.dumps(value,indent=1)+'\n').encode(),name
    print("PASS",name,flush=True)
names=['slot'+k[1:] for k in mk() if k.startswith('s')]+['B'+str(i) for i in range(29)]
entries={}
for name in names:
    for a,v,b in json.load(open(D/(name+'.json'))):
        assert a==b==violations(v,CELLS,6)
        entries[tuple(a)]=dict(labels=v,bits=6,removed=b)
for v,b,a in O+N:
    if tuple(a) in entries or len(a)==1:entries[tuple(a)]=dict(labels=v,bits=b,removed=a)
seq=sorted(entries,key=lambda a:(len(a),a))
rows=[entries[k] for k in seq]
write('records.json',rows)
def nm(s):return s.replace('slot','J').replace('B','Q')
write('lists.json',{nm(key):sorted(seq.index(tuple(sorted(v))) for v in sets(key)) for key in names})
rect_bad={}
for k in [61,62]:
    q=[set(x) for x,y,v in json.load(open(D/('project%d.json'%k)))]
    dis={s for s in rect if not any(a<=s for a in q)}
    rect_bad[str(k)]=sorted([sorted(s) for s in dis if not any(s<t for t in dis)])
write('excluded.json',rect_bad)
write('tests.json',sorted([sorted(set(a)|I) for a in json.load(open(D/'keep.json'))]))
