"""Check inherited degrees independently and apply exactly the proved deletions."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from collections import Counter
from itertools import combinations
from csv import DictReader
import sys
base = Path(__file__).resolve().parents[1]
with (base/'data/gap175.tsv').open(encoding='ascii') as f:
    old = list(DictReader(f,delimiter='\t'))
assert len(old)==len({(r['n'],r['profile']) for r in old})==603
kept=[r for r in old if r['status'] in ('retained','outside')]
assert len(kept)==478
walk={}
for line in (base/'results/real176.log').read_text().splitlines():
    n,p,a,b,c=line.split()
    assert int(a)>=1 and int(b)>=0 and c=='0'
    walk[n,p]=[a,b,c]
assert len(walk)==12
direct='12','111121222222322'
new=[]
for r in kept:
    n,p=r['n'],r['profile']
    a=list(map(int,p[:5]))
    # Number of separating pair splits is b_i+b_j-2*w_ij.
    pairs=list(combinations(range(5),2))
    w=dict(zip(pairs,map(int,p[5:]),strict=True))
    b=[sum(t for ij,t in w.items() if i in ij) for i in range(5)]
    d=sum(a)+sum(w.values())
    e=[int(n)-d+a[i]+a[j]+b[i]+b[j]-2*w[i,j] for i,j in pairs]
    assert len(a)==5 and min(e)>=0 and sum(e)==int(r['E'])
    assert sum(a)==int(r['A']) and 7*int(n)-3*d==6
    assert (r['status']=='outside')==(sum(a)<5)
    status=r['status']
    if (n,p) in walk or (n,p)==direct:
        assert status=='retained'
        status='signs' if (n,p) in walk else 'reciprocals'
        assert all(min(e[pairs.index(ij)] for ij in combinations(triple,2))==0
                   for triple in combinations(range(5),3))
    new.append([n,r['A'],r['E'],p,status,','.join(map(str,e))])
assert Counter(r[4] for r in new)==dict(outside=404,retained=61,signs=12,reciprocals=1)
remain=[r for r in new if r[4] in ('retained','outside')]
assert Counter(r[0] for r in remain)=={'12':198,'15':267}
assert all((6 if n=='12' else 4)<=int(e)<=12 and int(e)%2==0 for n,a,e,*_ in remain)
short=[r for r in remain if r[2]=='4']
assert len(short)==5 and all(r[0]=='15' for r in short)
for name,rows in [('gap',new),('four',short)]:
    out='n\tA\tE\tprofile\tstatus\tedges\n'+''.join('\t'.join(r)+'\n' for r in rows)
    path=base/'results'/(name+'176.tsv')
    if sys.argv[1:]==['--write']:
        path.write_bytes(out.encode('ascii'))
    assert path.read_bytes()==out.encode('ascii')
print('478 inputs, 13 exclusions, 465 retained including 404 outside.')
print('Survivors by degree and residual degree',sorted(Counter((int(r[0]),int(r[2])) for r in remain).items()))
print('Residual degree four',*(r[3] for r in short))
