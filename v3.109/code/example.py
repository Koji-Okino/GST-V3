"""Verify the explicit Section 4 example without reading its deletion log."""
import limit
from local import data,marks,rays,extend,prune,rank,P,LINEAR
labels,roots,qt=marks(0,'000212222')
assert roots==('F1','G1','I1','K1','M1')
V=sorted(rays(labels,roots,qt))
assert len(V)==72
D=data(labels,roots,V,[])
def compatible(i,ps):
    quotas=dict(zip(labels,qt))|dict.fromkeys(ps,1)
    return [row for row in D if all(len(row[3][k]|D[i][3][k])<=quota for k,quota in quotas.items())]
key=('I1','AJLMO')
assert D[0][2][key]==-2 and max(t[2][key] for t in compatible(0,[]))<=0
V=prune(0,labels,roots,qt,V,[],lambda *args:None)
assert len(V)==38
ps=LINEAR[:1]
V=sorted(extend(V,labels,roots,qt,ps[0],0))
D=data(labels,roots,V,ps)
assert len(D)==50 and all(len(row[3][ps[0]])<=1 for row in D)
sub=compatible(49,ps)
a,b,c=P[:3]
assert len(sub)==11 and rank((a,b))==rank((a,b,c))==2
assert (D[49][1][a]-D[49][1][c],D[49][1][b]-D[49][1][c])==(2,0)
assert all(min(t[1][a],t[1][b])>=t[1][c] for t in sub)
assert all('M1' not in (t[3]['I']|t[3]['L']) for t in sub)
assert 'M1' in D[49][3]['H']&D[49][3]['N']
print('000212222, test A at index 0, test B at index 49, 11 compatible columns verified.')
