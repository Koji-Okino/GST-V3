"""Cover the residual edge multiplicities by the possible local contributions."""
import limit
from pathlib import Path
from itertools import combinations
from collections import Counter
import csv
base=Path(__file__).resolve().parents[1]
V=range(5)
edges=list(combinations(V,2))
splits=[(i,) for i in V]+edges
# Entries consist of a type, a list of residual edges and a pair weight cost.
parts=[]
for i,ij in enumerate(edges):
    parts.extend([('D',[i],1),('X',[i,i],1),('Y',[i],2)])
    for j,kl in enumerate(edges):
        if not set(ij)&set(kl):
            if i<j:
                parts.append(('L',[i,j],0))
            parts.append(('M',[i,i,j],0))
for triple in combinations(V,3):
    parts.append(('T',[edges.index(ij) for ij in combinations(triple,2)],0))

def search(h,e,w,path):
    if not any(e):
        d,x,y,t,l,m=[sum(v[0]==name for v in path) for name in 'DXYTLM']
        if d>0 and max(x,y,l,m)<=d and y<=h-4+t+l+m:
            return path
        return
    first=next(i for i,v in enumerate(e) if v)
    for name,group,cost in parts:
        if first not in group or cost>w[group[0]]:
            continue
        f=e.copy()
        for j in group:
            f[j]-=1
        if min(f)<0:
            continue
        b=w.copy()
        b[group[0]]-=cost
        proof=search(h,f,b,path+[name+':'+','.join(''.join(str(k+1) for k in edges[j]) for j in group)])
        if proof:
            return proof

data=['n\tprofile\tstatus\twitness']
counts=Counter()
for r in csv.DictReader((base/'results/profiles174.tsv').read_text().splitlines(),delimiter='\t'):
    if r['stage']!='pass' or r['g']!='6':
        continue
    val=list(map(int,r['profile']))
    n=int(r['n'])
    e=[n-sum(v for s,v in zip(splits,val) if len(set(ij)&set(s))!=1) for ij in edges]
    assert min(e)>=0 and sum(e)==2*(n//3+4-sum(val[:5]))
    if sum(val[:5])<5:
        status,proof='outside',None
    else:
        proof=search(n//3,e,val[5:],[])
        status='pass' if proof else 'fail'
    counts[n,status]+=1
    if status=='fail':
        print('Excluded',n,r['profile'],sum(e))
    data.append('\t'.join((str(n),r['profile'],status,' '.join(proof) if proof else '-')))
for n in (12,15):
    print(n,*(counts[n,s] for s in ('outside','pass','fail')))
assert len(data)==616
target=base/'results/collisions174.tsv'
assert ('\n'.join(data)+'\n').encode()==target.read_bytes()
