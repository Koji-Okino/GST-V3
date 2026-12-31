"""Verify the linear combination certificate using separate integer arithmetic and branch representation."""
import stationary as t
from pathlib import Path
import json
D=json.loads((Path(__file__).resolve().parents[1]/'data'/'stationary.json').read_text())
supports=[]
for i,row in enumerate(D):
    if row[0]==0:
        _,den,number,*a=row
        direct=a[:2*number];branched=a[2*number:]
        terms=[(t.weak[x],y)for x,y in zip(direct[::2],direct[1::2],strict=True)]
        supp=0
        for m,j,k in zip(branched[::3],branched[1::3],branched[2::3],strict=True):
            assert 0<=m<len(t.splits)and 0<=j<len(t.splits[m])<=8
            terms.append((t.splits[m][j],k))
            supp|=1<<(8*m+j)
        assert all(k>0 for _,k in terms)and den>0
        assert [sum(k*x[h]for x,k in terms)for h in range(t.size)]==[a*den for a in t.target]
    else:
        _,m,*a=row
        assert 0<=m<len(t.splits) and len(a)==len(t.splits[m])
        supp=0
        for j,r in enumerate(a):
            assert 0<=r<i
            supp|=supports[r]&~(1<<(8*m+j))
    supports.append(supp)
assert not supports[-1]
print(f'checked {len(D)} rows')
