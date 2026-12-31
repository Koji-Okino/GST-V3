"""Seven-completion loci in the inherited five-record list."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
import sys
from collections import Counter
from csv import DictReader
from itertools import combinations

ROOT = Path(__file__).resolve().parents[1]
LABELS = "1 2 3 4 5 12 13 14 15 23 24 25 34 35 45".split()
V = {s: tuple(int(i in s)-int('5' in s) for i in '1234') for s in LABELS}

def det(M):
    if len(M) == 1:
        return M[0][0]
    return sum((-1)**j*x*det([r[:j]+r[j+1:] for r in M[1:]])
               for j,x in enumerate(M[0]) if x)

def independent(S):
    return any(det([tuple(V[s][i] for i in I) for s in S])
               for I in combinations(range(4),len(S)))

def flat(S):
    return frozenset(t for t in LABELS if not independent((*S,t)))

LINES = {frozenset(e):flat(e) for e in combinations(LABELS,2)}
PLANES = {flat(e) for e in combinations(LABELS,3) if independent(e)}
assert len(set(LINES.values())) == 55 and len(PLANES) == 45
assert max(map(len,LINES.values())) == 3

def line(a,b):
    return LINES[frozenset((a,b))]

def ordered(S):
    return sorted(S,key=LABELS.index)

def read(name):
    with (ROOT/'data'/name).open(encoding='ascii') as f:
        return list(DictReader(f,delimiter='\t'))

def output(name,header,data):
    buf=header.replace(' ','\t')+'\n'+''.join('\t'.join(map(str,r))+'\n' for r in data)
    p=ROOT/'results'/name
    if sys.argv[1:]==['--write']:
        p.write_bytes(buf.encode('ascii'))
    assert p.read_bytes()==buf.encode('ascii')

def joined(S):
    return ','.join(ordered(S))

five=read('five177.tsv')
assert len(five)==len({(r['profile'],r['observed']) for r in five})==5166
assert len({r['profile'] for r in five})==196
assert Counter(int(r['bound177']) for r in five)=={1:1135,2:404,4:2814,5:172,6:591,7:47,8:3}
rho2={r.split()[0] for r in (ROOT/'data/minimum163.txt').read_text().splitlines()}
assert len(rho2)==14 and Counter(int(r['bound177']) for r in five if r['profile'] in rho2)=={1:183,2:39,4:562}
rows=read('seven177.tsv')
assert rows==[r for r in five if int(r['bound177'])>=7]
out=[]
counts=Counter()
for num,row in enumerate(rows,1):
    profile=row['profile']
    w=dict(zip(LABELS,map(int,profile),strict=True))
    O=set(row['observed'].split(','))
    a,b=[s for s in w if w[s]>=2 and s not in O]
    L=line(a,b)
    assert w[a]==w[b]==2 and sum(w[s] for s in L)==4 and O.isdisjoint(L)
    assert all(not O<=plane for plane in PLANES)
    J=[s for s in w if w[s]>2*(s in O) and s not in L]
    assert any(w[s]==1 for s in J)
    Z={s:flat((a,b,s)) for s in J}
    assert max(sum(w[i] for i in plane-L) for plane in PLANES if L<=plane)>=4
    tag='other'
    data=('-','-','-')
    if row['bound177']=='8':
        tag='eight'
    for plane in set(Z.values()):
        T=ordered(plane&set(J))
        if len(T)<2 or len(plane&O)!=1:
            continue
        k,=plane&O
        s,t=T
        assert w[s]==w[t]==1 and line(s,t)=={k,s,t}
        assert all(c not in line(k,s) for c in (a,b))
        assert tag=='other' and row['bound177']=='7'
        clusters={flat((k,s,i))&(O-{k}) for i in O-{k}}
        sizes=tuple(sorted(map(len,clusters)))
        assert sizes in [(2,2),(1,1,2)]
        tag='paired'
        data=(k,joined(T),'|'.join(sorted(map(joined,clusters))))
        counts[sizes]+=1
    out.append((num,profile,row['observed'],row['bound177'],a,b,tag,*data))
assert Counter(r[6] for r in out)=={'paired':31,'eight':3,'other':16}
assert out[1][1:6]==('100001222122221','13,24,25,34,35','8','14','15')
output('seven178.tsv','id profile observed bound a b case k simple groups',out)
print('196 profiles, 5166 choices, 784 at total real multiplicity two.')
print('Bounds 7 and 8:',len(rows),'paired:',sum(counts.values()))
for s in sorted(counts):
    print('Groups',s,counts[s])
