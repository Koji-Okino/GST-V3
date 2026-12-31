"""Check the recorded tuples directly with the displayed row functionals.
Uses neither the cached flat test nor the span routines of the enumerators.
This checks the output conditions, not completeness of enumeration.
"""
import limit
from collections import Counter
from functools import cache
from pathlib import Path
from csv import DictReader
from sympy import Matrix
from contacts import planes, res, system
from local import pr

rows = Matrix([
    [0,0,0,1], [0,0,1,0], [0,0,1,-1], [0,-1,1,0], [-1,0,0,1],
    [0,-1,1,1], [0,-1,1,-1], [-1,0,1,1], [-1,0,-1,1],
    [1,-1,0,-1], [1,-1,1,0]])
assert rows.rank()==4
for i,p in enumerate(planes):
    assert Matrix([list(rows.row(i)),pr[p]]).rank()==1

@cache
def rank(indices):
    return rows[sorted(indices),:].rank() if indices else 0

@cache
def flat(indices):
    return all(rank(indices|{i})>rank(indices) for i in range(11) if i not in indices)

def parse(s):
    d=Counter()
    if s=='-':return d
    for y in s:
        if y=='2':
            assert d[last]==1
            d[last]=2
        else:
            assert y.isalpha() and y not in d
            d[y]=1
            last=y
    return d

def audit(path):
    counts=Counter()
    scaled=Counter()
    systems={'A':system('012222222'),'N':system('112222212')}
    with Path(path).open(encoding='ascii') as file:
        for row in DictReader(file,delimiter='\t'):
            owner=row['case']
            s=systems[owner]
            name=row['flag']
            F=[frozenset()]
            if name!='-':
                F.extend(frozenset(int(i)-1 for i in part.split(','))
                         for part in name.split('/'))
            F.append(frozenset(range(11)))
            assert all(a<b and flat(a) for a,b in zip(F,F[1:]))
            m={p:parse(row[p]) for p in 'GMKN'}
            assert all(sum(c[y] for c in m.values())<=s['cap'][y] for y in s['labels'])
            if owner=='N':
                assert m['M']['N'] and m['G']['H']+m['G']['J']
            else:
                assert not m['N'] and m['G']['L'] and name!='-'
            for p in 'GMKN' if owner=='N' else 'GMK':
                assert set(m[p]) <= set(s['labels'])
                a=[int(p in pl)+sum(m[p][y] for y in pl+r) for pl,r in zip(planes,res)]
                for b,c in zip(F,F[1:]):
                    for i in c-b:
                        above=b|frozenset(j for j in c-b if a[j]>a[i])
                        assert rank(above|{i})>rank(above)
            why=row['decision']
            assert (why=='empty')==(int(row['rays'])==0)
            if why in ('scale','zoom'):
                assert F[-2]=={1,5}
                assert all(m['G'][y]==1 for y in 'FHIJL')
                assert all(m['G'][y]==0 for y in 'ABNOWV')
                scaled[owner,name]+=1
            if why.startswith('D'):assert m['G'][why[-1]]==1
            if why=='O in W':assert m['M']['O']==1
            counts[owner]+=1
    assert scaled=={('N','2,6'):4,('N','6/2,6'):20,('A','2,6'):3,
                    ('A','2/2,6'):3,('A','6/2,6'):12}
    assert counts=={'N':227,'A':113}
    print('Direct rational ranks for 11 displayed rows and 340 multiplicity assignments passed.')
    print('All 42 scalings: highest layer misses 2 and 6 only. Flags',sorted(scaled.items()))
    # Contact equalities in the order F,H,I,J,L from rows 3,4,5,10,11.
    mat=Matrix([[int(y in planes[i-1]) for y in 'FHIJL'] for i in (3,4,5,10,11)])
    diff=Matrix([list(mat.row(i)-mat.row(0)) for i in range(1,5)])
    assert diff.nullspace()==[Matrix([1]*5)]
    assert systems['N']['top'][0]-systems['N']['top'][3]==sum(
        (v*systems['N']['x'][y] for v,y in zip((1,1,-1,-1),'BFHI')),systems['N']['z'])
    print('Equal evaluation differences have rank 4 and kernel (1,1,1,1,1).')
if __name__=='__main__':
    audit(Path(__file__).resolve().parents[1]/'results'/'assignments.tsv')
