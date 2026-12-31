"""Read the TSVs directly. Use (6) rather than scaled normals for flat tests.
This checks reported assignments, incidences and table (43) without regenerating cones.
"""
import limit
from pathlib import Path
from itertools import combinations
from functools import cache
from collections import Counter
from math import gcd
import csv,ast
from sympy import Matrix
root=Path(__file__).resolve().parents[1]
def table(name):
    with (root/'results'/name).open(encoding='ascii',newline='') as f:
        return list(csv.reader(f,delimiter='\t'))
def parse(s):
    import re
    ans={k:int(n or 1) for k,n in re.findall(r'([A-Z])(2?)',s)}
    assert s==(''.join(k+('2' if v==2 else '') for k,v in ans.items()) or '-')
    return Counter(ans)
R=Matrix([[0,0,0,1],[0,0,1,0],[0,0,1,-1],[0,-1,1,0],[-1,0,0,1],
          [0,-1,1,1],[0,-1,1,-1],[-1,0,1,1],[-1,0,-1,1],
          [1,-1,0,-1],[1,-1,1,0]])
blocks=dict(zip('ABFGHIJKLMNO','1 2 12 13 14 15 23 24 25 34 35 45'.split()))
fixed='GKM'
labels='ABFHIJLNOQZPSWV'
E=Matrix([[int((k in block)!=('5' in block)) for k in '1234'] for block in blocks.values()])
rows=[''.join(y for y,h in zip(blocks,(R*E.T).row(j)) if not h) for j in range(11)]
planes={frozenset(i for i,x in enumerate(E*N[0]) if x==0)
        for trip in combinations(range(12),3) if len(N:=E[list(trip),:].nullspace())==1}
assert len(planes)==45
@cache
def rank(t):
    return R[sorted(t),:].rank()
U=frozenset(range(11))
@cache
def flat(t):
    return all(rank(t|{i})>rank(t) for i in U-t)
D=[frozenset(t) for n in range(1,11) for t in combinations(range(11),n) if flat(frozenset(t))]
assert Counter(rank(x) for x in D)=={1:11,2:39,3:38}
assert [sum(all(a<b for a,b in zip(seq,seq[1:])) for seq in combinations(D,k)) for k in range(4)]==[1,88,392,353]
print('Indicator planes 45. Flats 11 39 38. Flags 1 88 392 353.')
records=table('assignments.tsv')[1:]
keep={}
for f,g,k,m,n,test in records:
    flag=[frozenset()]+([] if f=='-' else [frozenset(int(i)-1 for i in h.split(',')) for h in f.split('/')])+[U]
    assert all(flat(a) and a<b for a,b in zip(flag,flag[1:]))
    triples=list(map(parse,[g,k,m]))
    assert all(sum(d[y] for d in triples)<=1+int(y in 'FHIJLNO') for y in labels)
    for c,d in zip(fixed,triples):
        assert set(d)<=set(labels)
        vals=[int(c in b)+sum(d[y] for y in b+r) for b,r in zip(rows,'-----QZPSWV')]
        for lo,hi in zip(flag,flag[1:]):
            for i in hi-lo:
                # If i is forced by strictly higher vanishing and earlier levels, fail.
                t=lo|{j for j in hi-lo if vals[j]>vals[i]}
                assert rank(t|{i})>rank(t)
    if test=='retain':keep[f,g,k,m]=int(n)
assert len(records)==4588 and len(keep)==1161
print('Degree and layer conditions checked for 4588 assignments.')
names,*data=table('rays.tsv')
rays=[tuple(map(int,d)) for d in data]
assert len(rays)==431 and rays==sorted(set(rays)) and all(gcd(*v)==1 and min(v)>=0 for v in rays)
used=set()
cones=[]
for f,g,k,m,seq in table('cones.tsv')[1:]:
    ids=[int(i)-1 for i in seq.split(',')]
    assert ids==sorted(set(ids)) and min(ids)>=0 and max(ids)<431 and len(ids)==keep.pop((f,g,k,m))
    ds=dict(zip('GKM',map(parse,(g,k,m))))
    for j,(c,y) in enumerate(names):
        assert bool(ds[c][y])==any(rays[i][j] for i in ids)
    cones.append(set(ids))
    used.update(ids)
assert not keep and used==set(range(431))
print('Complete retained contact supports 1161. Primitive ray indices 431.')
source=(root/'code/heights116.py').read_text('ascii')
spec=next(ast.literal_eval(s.value) for s in ast.parse(source).body if isinstance(s,ast.Assign))
assert len(spec)==12
manuscript=(root/'paper.tex').read_text('utf-8')
for S,p,q,b,mark,extra in spec:
    def value(v):
        u=dict(zip(names,v))
        def total(T):
            return sum(u[('G' if y!='P' else 'K')+y] for y in T)
        val=b*(p*total(labels[:9])-q*total(S))
        for term in extra.split():
            d,t=term.split('*')
            val+=int(d)*(u[t[0]+t[2]]-u[t[1:]])
        return val
    vals=list(map(value,rays))
    assert min(vals)>=0
    zero={i for i,x in enumerate(vals) if x==0}
    eq=set().union(*(c for c in cones if c<=zero))
    assert all(rays[i][names.index(mark)]==0 for i in eq)
    row='&'.join(map(str,[S,str(p)+'/'+str(q),b,mark,len(zero),len(eq)]))
    assert row in manuscript
print('All 12 certificates, strictness witnesses and rows of (43) checked.')
