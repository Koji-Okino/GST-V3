"""Reconstruct (26), restrict to the support at G, and test all derivative decisions."""
import limit
from collections import Counter
from csv import DictReader
from functools import cache
from pathlib import Path
from sympy import Matrix
from audit115 import rows, parse
from contacts import planes, res, dot, dotrow
import Nstationary as N
import Astationary as A

@cache
def coordinates(owner):
    s = N.s if owner == 'N' else A.s
    letters = ''.join(y for c,y in s['key'] if c=='G1')
    assert letters == ('ABFHIJLNOQZSWV' if owner=='N' else 'BFHIJLNOQZSWV')
    ge = rows*Matrix([1,0,1,0])
    through = [i for i,x in enumerate(ge) if x==0]
    assert through == [0,7]
    mat = rows.row_join(Matrix([
        [-ge[i]*int(c in pl+r) for c in letters]+[-int(k==i) for k in through]
        for i,(pl,r) in enumerate(zip(planes,res))]))
    basis = Matrix.hstack(*mat.nullspace())
    names = list(letters)+[planes[i] for i in through]
    forms = {c:basis.row(i) for i,c in enumerate(names,4)}
    assert all(any(forms[c]) for c in letters)
    # -r2+r3+r4-r7 and r2-r3+r4-r6, using the row numbering in (5).
    for signs,triple in [((-2,3,4,-7),'INZ'),((2,-3,4,-6),'HLQ')]:
        x,y,z = triple
        combination = sum(((1 if i>0 else -1)*mat.row(abs(i)-1) for i in signs),
                          Matrix.zeros(1,mat.cols))
        target = Matrix.zeros(1,mat.cols)
        for c,v in zip(triple,(-2,1,1)):
            target[4+names.index(c)] = v
        assert combination == target and 2*forms[x] == forms[y]+forms[z]
    bounds = {c:s['u']('G1',c) for c in letters}
    for i in through:
        bounds[planes[i]] = s['top'][i]-s['D']['G1']-sum(
            (s['u']('G1',y) for y in planes[i]+res[i]),s['z'])
    return letters,forms,bounds

def flags(name):
    if name=='-': return ()
    return tuple(sum(1 << (int(i)-1) for i in part.split(',')) for part in name.split('/'))

@cache
def cone(owner,name,G,M,K,NN):
    s = N.s if owner=='N' else A.s
    marks = dict(zip('GMKN',(G,M,K,NN)))
    at = {c:frozenset(y for t,y in s['key'] if t[0]==c and y in marks[c]) for c in 'GMKN'}
    if owner=='N':
        keep = tuple(i for i,(c,y) in enumerate(s['key']) if y in at[c[0]])
        return N.cone(flags(name),keep)
    return [u for u,v in A.joint(flags(name),[at[c] for c in 'GKM'])]

def check(path):
    total, zero, empty = Counter(), Counter(), Counter()
    with Path(path).open(encoding='ascii') as f:
        for d in DictReader(f,delimiter='\t'):
            if not d['decision'].startswith('D'):continue
            owner,y = d['case'],d['decision'][-1]
            letters,forms,bounds = coordinates(owner)
            G = parse(d['G'])
            assert G[y]==1
            total[owner]+=1
            rays = cone(owner,d['flag'],*(d[c] for c in 'GMKN'))
            assert len(rays)==int(d['rays'])>0
            def positive(row):
                h = dotrow(row)
                values = [dot(v,h) for v in rays]
                return min(values)>=0 and max(values)>0
            assert positive(bounds[y])
            absent = [c for c in letters if G[c]==0]
            # Keep both row coordinates. Only the vanishing part contacts are removed.
            smaller = [c for c in forms if c not in absent and positive(bounds[y]-bounds[c])]
            def in_span(names):
                mat = Matrix.zeros(0,forms[y].cols)
                for c in names:
                    mat = mat.col_join(forms[c])
                return mat.col_join(forms[y]).rank()==mat.rank()
            assert in_span(absent+smaller)
            vanishes = in_span(absent)
            assert vanishes == any(y in t and set(t)-{y}<=set(absent) for t in ('INZ','HLQ'))
            if vanishes:zero[owner,y]+=1
            if not smaller:
                assert vanishes
                empty[owner,y,d['flag'].split('/')[0]]+=1
    print('Derivative decisions verified:',sorted(total.items()))
    print('Zero on the restricted space:',sum(zero.values()),sorted(zero.items()))
    print('Empty smaller-bound list after restriction:',sum(empty.values()),sorted(empty.items()))
    assert total=={'N':94,'A':59}
    assert zero=={('N','H'):30,('N','I'):20,('N','Z'):2,('A','I'):16}
    assert empty=={('N','I','2'):16,('A','I','2'):12}

if __name__=='__main__':
    check(Path(__file__).resolve().parents[1]/'results'/'assignments.tsv')
