"""Verify the F,O example in the common bilinear basis."""
import limit
from values122 import build,c
from itertools import product
from math import gcd
i,w,d,q,r,leaves=c.get('values122')[2]
assert (i,w,d,q,r)==(7,'AoGkNfNbHM','FHO','F','O')
(mask,cert),=leaves
assert mask==[-1]*7 and dict(cert)[434]==6870
V=(1,1,-1,0,-1)
assert {x for x,z in c.blocks.items() if sum(V[int(k)-1] for k in z)==0}==set('GIJL')
vectors=[v for v in product(range(-2,3),repeat=5) if sum(v)==0 and gcd(*v)==1 and v>tuple(-k for k in v)]
visible=[v for v in vectors if sum(v[:2])]
t,marks,inv,gaps=list(c.chart(w,d,q))[visible.index(V)]
assert t==2 and gaps==[(7,8),(8,9)] and marks.index(9)<marks.index(1)
assert inv=={2:1,'I':1,'J':1,'L':1}
labels=[j for j,k in enumerate(w.upper()) if k not in 'FO']+list('IJL')+['total']
z=[int(x=='total')-inv.get(x,0) for x in labels]
a=[int(x==9) for x in labels]
n=len(labels)
expected=[z[i]*z[j]-a[i]*z[j]-z[i]*a[j] for i in range(n) for j in range(n)]
assert build(w,d,q,r)[0][434].tolist()==expected
print('F,O example: G I J L invisible, B-H and H-M forced, strict row 434, weight 6870.')
