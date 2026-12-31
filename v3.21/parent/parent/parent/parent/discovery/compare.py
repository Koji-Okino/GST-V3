"""Replay the last refinement with and without the Q19 inference."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'code'))
from boxes import *
rows={k:screen(k)[0] for k in groups}
relaxed={**rows}
relaxed['Q19']=sorted(t for t in raw('Q19') if closed(t[0]) and not union(t[0])&old.Q[19])
assert set(relaxed['Q19'])-set(rows['Q19'])=={((83,84),)}
assert {j for j in active if V[j]<=union((83,84))|{63}}=={83,84,85,86}
def stats(candidates):
    g={()}
    for keys in [A,B]+[(k,) for k in C]:
        u=shapes(keys,candidates)
        g={join(a,b) for a in g for b in u}
    print('Q19',len(candidates['Q19']),'shapes',len(g),'degrees',len(set(map(prod,g))),'maximum',max(map(prod,g)))
    return g
before=stats(relaxed)
after=stats(rows)
assert after==set(map(tuple,load('data/upper.json')['shape_list'])) and after<before
print('Discarded candidate shapes',len(before-after))
