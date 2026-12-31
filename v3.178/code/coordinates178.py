"""Alternate coordinates for (32) and the coefficient rows in Proposition 1."""
from pathlib import Path
from runpy import run_path
from itertools import combinations
from csv import DictReader
from collections import Counter,defaultdict
run_path(str(Path(__file__).resolve().with_name('limit.py')))
from sympy import Matrix, symbols, expand
base=Path(__file__).resolve().parents[1]
def read(p):
    with (base/p).open(encoding='ascii') as f:
        return list(DictReader(f,delimiter='\t'))
rows=read('data/five177.tsv')
labels=[''.join(t) for i in (1,2) for t in combinations('12345',i)]
def weights(p):
    return dict(zip(labels,map(int,p),strict=True))
profiles={r['profile'] for r in rows}
choices={(p,','.join(sorted(c))) for p in profiles for c in combinations(
    [s for s,w in weights(p).items() if w>=2],5)}
assert len(rows)==len(choices)==5166 and choices=={(r['profile'],r['observed']) for r in rows}
v={s:Matrix([int(str(i) in s)-int(str(i+1) in s) for i in range(1,5)]) for s in labels}
last=read('results/seven178.tsv')
counts=Counter()
for r in last:
    O=r['observed'].split(',')
    w=weights(r['profile'])
    a,b=[s for s in labels if w[s]>=2 and s not in O]
    assert (a,b)==(r['a'],r['b'])
    # Project away from a,b by using the two linear equations of their line.
    axes=Matrix.hstack(v[a],v[b]).T.nullspace()
    assert len(axes)==2
    fibers=defaultdict(list)
    for s in labels:
        x,y=(f.dot(v[s]) for f in axes)
        if x or y:
            fibers[x/y if y else None].append(s)
    paired=0
    for plane in fibers.values():
        ks=[s for s in plane if s in O]
        simple=[s for s in plane if w[s]==1]
        if len(ks)!=1 or len(simple)!=2:
            continue
        k,=ks
        s,t=simple
        if Matrix.hstack(v[s],v[t],v[k]).rank()!=2:
            continue
        assert r['case']=='paired' and k==r['k'] and ','.join(simple)==r['simple']
        paired+=1
        other=[x for x in O if x!=k]
        change=Matrix.hstack(v[k],v[other[0]],v[b],v[a]).inv()
        x,y,u,z=change*v[s]
        assert x and y==0 and u and z
        change=Matrix.diag(1,1,x/u,x/z)*change
        assert change*v[s]==Matrix([x,0,x,x])
        x,y,u,z=change*v[t]
        assert x and not y and u==z and u and u!=x
        groups=defaultdict(set)
        for i in other:
            x,y,u,z=change*v[i]
            assert y
            groups[(u-z)/y].add(i)
        got={frozenset(items) for items in groups.values()}
        assert got=={frozenset(group.split(',')) for group in r['groups'].split('|')}
        counts[tuple(sorted(map(len,got)))]+=1
    assert paired==int(r['case']=='paired')
assert counts=={(1,1,2):20,(2,2):11}
A,B,g,h,c,d=symbols('A B g h c d')
assert expand((g-c*A)*(-h+d*B)-(g-d*A)*(-h+c*B)-(c-d)*(h*A-g*B))==0
print('Regenerated all 5166 choices from 196 profiles.')
print('Adjacent differences: 31 coordinate systems, 20 + 11 group patterns.')
print('Determinant of the two undivided rows verified.')
