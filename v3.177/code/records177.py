"""Incidence certificates for the improvements to five-record recovery."""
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

def improve(row):
    old=int(row['bound176'])
    if old<5:
        return old,'-',()
    w=dict(zip(LABELS,map(int,row['profile']),strict=True))
    O=set(row['observed'].split(','))
    a,b=[s for s in w if w[s]>=2 and s not in O]
    L=line(a,b)
    J=[s for s in w if w[s]>2*(s in O) and s not in L]
    Z={s:flat((a,b,s)) for s in J}
    I={s:Z[s]&O for s in J}
    X=[s for s in J if len(I[s])==2]
    if not X:
        return old,'-',()
    assert w[a]==w[b]==2 and sum(w[t] for t in L)==4 and not L&O
    assert any(independent(T) for T in combinations(O,4))
    assert all(sum(w[t] for t in Z[x]-L)==5 for x in X)
    assert all(len(line(c,x)&O)<=1 for c in (a,b) for x in X)
    def flag(c,x):
        return bool(line(c,x)&O)
    def cert(n,m,x,s='-',u='-',v='-'):
        assert n<old
        return n,m,(a,b,x,s,joined(I[x]),u,v)
    for c in (a,b):
        for x,y in combinations(X,2):
            if flag(c,x)!=flag(c,y):
                return cert(4,'forced',x,y,c,joined(I[y]))
    eB=1 if flag(a,X[0]) else 2
    eA=1 if flag(b,X[0]) else 2
    S=[s for s in J if w[s]==1 and not I[s]]
    if old>=5:
        for x in X:
            for s in J:
                if w[s]!=1 or len(I[s])!=1 or flag(a,s) or flag(b,s):
                    continue
                i,j=ordered(O-I[x]-I[s])
                for t in (i,j):
                    rz=t in flat((a,x,s))
                    lz=t in flat((b,x,s))
                    if rz!=lz and (eB==1 if rz else eA==1):
                        return cert(4,'zero',x,s,t,'r' if rz else 'l')
                if x in O and independent((x,s,i,j)):
                    return cert(4,'rank',x,s,i,j)
    if old>=6 and eA!=eB:
        for x in X:
            for s in S:
                for t in ordered(O-I[x]):
                    rz=t in flat((a,x,s))
                    lz=t in flat((b,x,s))
                    if rz!=lz and (eB==1 if rz else eA==1):
                        return cert(5,'mixed',x,s,t,'r' if rz else 'l')
    if old>=6 and eA==eB==1:
        for x in X:
            if x not in O:
                continue
            j,=I[x]-{x}
            for s in S:
                for c in (a,b):
                    for i in ordered(O-{j}):
                        F=flat((s,c,i))&(O-{j})
                        if len(F)==2:
                            return cert(5,'partner',x,s,c,joined(F))
        for s in S:
            for i,j in combinations(ordered(O),2):
                if s in line(i,j):
                    return cert(5,'repeat',X[0],s,i,j)
        if old>=7:
            for s in S:
                for T in combinations(ordered(O),3):
                    W=flat((s,T[0],T[1]))
                    if W&O==set(T):
                        return cert(6,'line',X[0],s,joined(T))
    return old,'-',()

old=read('five176.tsv')
key=lambda r:(r['profile'],r['observed'])
profiles={key(r)[0] for r in old}
expected={(p,','.join(sorted(o))) for p in profiles for o in combinations(
          [i for i,w in zip(LABELS,p,strict=True) if int(w)>=2],5)}
assert len(profiles)==196 and len(old)==len(expected)==5166 and expected==set(map(key,old))
new=[];details=[]
for r in old:
    n,m,info=improve(r)
    prev=int(r['bound176'])
    if n!=prev:
        details.append((*key(r),m,*info))
    new.append((*key(r),prev,n,m))
low={r.split()[0] for r in (ROOT/'data/minimum163.txt').read_text().splitlines()}
assert len(low)==14 and Counter(r[3] for r in new if r[0] in low)=={1:183,2:39,4:562}
assert list(map(key,read('eight176.tsv')))==[r[:2] for r in new if r[3]==8]
counts=Counter(r[3] for r in new)
moves=Counter((r[4],r[2],r[3]) for r in new if r[2]!=r[3])
print('196 profiles, 5166 choices, 784 at real multiplicity two.')
print('Upper bounds',sorted(counts.items()))
print('Improvements',len(details),sorted(moves.items()))
output('five177.tsv','profile observed bound176 bound177 method',new)
output('witnesses177.tsv','profile observed method a b x s inner u v',details)
output('seven177.tsv','profile observed bound176 bound177 method',[r for r in new if r[3]>=7])
assert counts=={1:1135,2:404,4:2814,5:172,6:591,7:47,8:3}
assert moves=={('forced',5,4):65,('forced',7,4):93,('zero',5,4):216,('rank',5,4):17,
               ('mixed',6,5):4,('mixed',7,5):15,('partner',7,5):47,
               ('repeat',7,5):12,('line',7,6):12}
assert len(details)==481
