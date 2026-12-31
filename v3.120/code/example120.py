"""Reconstruct the example from row 8 of (55) directly from its signed word."""
import limit
import json
from pathlib import Path
from itertools import combinations
path=Path(__file__).resolve().parents[1]/'data/twoaxis.json'
[(i,w,d,Q,R,_)]=[s for s in json.loads(path.read_text('ascii')) if s[0]==8]
assert (w,d,Q,R)==('AlGNfNokbMi','FILO','F','L')
p=w.upper().index(Q)
line=(w+w.swapcase())[p:p+len(w)+1]
assert line=='fNokbMiaLgnF'
v=(1,0,0,0,-1)
blocks=[(i,) for i in range(5)]+list(combinations(range(5),2))
b={c:sum(v[i] for i in h) for c,h in zip('ABCDEFGHIJKLMNO',blocks)}
invisible=''.join(c for c in 'ABFGHIJKLMNO' if b[c]==0)
t=9-sum(1+int(c in 'FHIJLNO') for c in invisible)
assert invisible=='BIJKM' and t==2
sign=1
vals=[]
for j,c in enumerate(line):
    if c.upper() in invisible:
        if c.upper() not in d:sign=-sign
    else:
        vals.append((j,sign*b[c.upper()]*(1 if c.isupper() else -1)))
gaps=[(j,k) for (j,u),(k,z) in zip(vals,vals[1:]) if u*z<0]
ends=[line[j]+line[k] for j,k in gaps]
assert ends==['No','gn']
eps=(-1)**sum(k<=line.upper().index(R) for j,k in gaps)
assert eps==-1
print('Row 8:',line,'invisible:',invisible,'residual degree:',t,'gaps:',*ends,'product sign:',eps)
