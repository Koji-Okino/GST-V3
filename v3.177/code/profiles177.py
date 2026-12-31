"""Check the seven exclusions against the entire inherited profile list."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name('limit.py')))
from itertools import combinations
from collections import Counter
from csv import DictReader
import sys
root=Path(__file__).resolve().parents[1]
def read(path):
    with (root/path).open(encoding='ascii') as f:
        return list(DictReader(f,delimiter='\t'))
def table(rows):
    return ('n\tA\tE\tprofile\tstatus\tedges\n'+''.join('\t'.join(r)+'\n' for r in rows)).encode('ascii')
old=read('data/gap176.tsv')
assert len(old)==len({(r['n'],r['profile']) for r in old})==478
kept=[r for r in old if r['status'] in ('retained','outside')]
assert len(kept)==465
rules={}
for name,count in [('real',5),('fiber',1)]:
    lines=(root/'results'/(name+'177.log')).read_text(encoding='ascii').splitlines()
    lines=[s for s in lines if s[0].isdigit()]
    assert len(lines)==count
    for line in lines:
        p,*data=line.split()
        assert int(data[0])>=int(data[1])>0
        rules[p]=name
rules['111111122223323']='sextics'
assert len(rules)==7
assert set(rules)=={r['profile'] for r in kept if r['n']=='12' and r['E']=='6'}
out=[]
for r in kept:
    n,p=r['n'],r['profile']
    a=list(map(int,p[:5]))
    pairs=list(combinations(range(5),2))
    w=dict(zip(pairs,map(int,p[5:]),strict=True))
    d=sum(a)+sum(w.values())
    b=[sum(t for ij,t in w.items() if i in ij) for i in range(5)]
    e=[int(n)-d+a[i]+a[j]+b[i]+b[j]-2*w[i,j] for i,j in pairs]
    assert min(e)>=0 and sum(e)==int(r['E']) and ','.join(map(str,e))==r['edges']
    assert sum(a)==int(r['A']) and 7*int(n)-3*d==6
    assert (r['status']=='outside')==(sum(a)<5)
    status=r['status']
    if p in rules:
        assert (n,status,sum(a),d,sum(e))==('12','retained',5,26,6)
        status=rules[p]
    out.append([n,r['A'],r['E'],p,status,r['edges']])
assert Counter(r[4] for r in out)==dict(outside=404,retained=54,real=5,fiber=1,sextics=1)
left=[r for r in out if r[4] in ('retained','outside')]
counts=Counter((int(r[0]),int(r[2])) for r in left)
assert counts=={(12,8):54,(12,10):57,(12,12):80,(15,4):5,(15,6):12,(15,8):37,(15,10):165,(15,12):48}
assert table([r for r in left if r[2]=='4'])==(root/'data/four176.tsv').read_bytes()
assert Counter((r[0],r[4]) for r in left)=={('12','outside'):191,('15','outside'):213,('15','retained'):54}
boundary=[r for r in left if (r[0],r[2]) in [('12','8'),('15','4')]]
for name,rows in [('gap',out),('boundary',boundary)]:
    path=root/'results'/(name+'177.tsv')
    if sys.argv[1:]==['--write']:
        path.write_bytes(table(rows))
    assert table(rows)==path.read_bytes()
print('465 inputs, 7 exclusions, 458 retained including 404 outside.')
print('Survivors by degree and residual degree',sorted(counts.items()))
print('Boundary profiles',len(boundary))
