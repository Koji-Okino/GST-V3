"""Reproduce the nine-root obstruction. Argument: optional output path."""
import limit
from pathlib import Path
from functools import lru_cache
from itertools import product, combinations
from collections import Counter
import sys
import sympy as sp

ROOT = Path(__file__).resolve().parents[1]
ORDER = 'ABFHIJLNO'
QUAD = ORDER[2:]
blocks = [(1,), (2,)] + list(combinations(range(1,6),2))
e = {c: tuple(int((i in b) != (5 in b)) for i in range(1,5))
     for c,b in zip('ABFGHIJKLMNO',blocks,strict=True)}

@lru_cache(None)
def rank(chars):
    return sp.Matrix([e[x] for x in chars]).rank()

@lru_cache(None)
def plane(triple):
    assert rank(triple)==3
    return ''.join(y for y in e if rank(triple+y)==3)

def obstruction(m):
    full = ''.join(z for z in ORDER if m[z]==2)
    assert len(full)>=3
    pairs = [a+b for a,b in combinations(full,2)]
    for ab in pairs:
        for x in e:
            if x not in ab and rank(ab+x)<3:
                return ('line',ab,x,'','','','','','')
    stationary = {z: 1+int(z in QUAD)-m.get(z,0) for z in e}
    assert sum(stationary.values())==10
    for x in ORDER:
        if not m[x]: continue
        values = {}
        for ab in pairs:
            if x in ab: continue
            subset = plane(ab+x)
            degree = 5-sum(stationary[y] for y in subset)
            values.setdefault(degree,(ab,subset,degree))
        if len(values)>1:
            first,second = list(values.values())[:2]
            return ('degree','',x,*first,*second)
    raise AssertionError(m)

def main(path=None):
    assert all(rank(''.join(t))==3 for t in combinations(QUAD,3))
    assert all(rank('AB'+t)==3 for t in QUAD if t!='F')
    words = [s.split()[1].upper() for s in (ROOT/'data/survivors.txt').read_text().splitlines()]
    marks = {''.join(x for x in QUAD if x in w) for w in words}
    assert len(words)==48 and marks=={'','I','L','N','O','IL','IO','LN','NO'}
    print('Marked quadratic subsets:',sorted(marks))
    rows = ['motion_'+ORDER+'\ttest\tcenter\tX\tpair_1\tplane_1\tdegree_1\tpair_2\tplane_2\tdegree_2']
    counts = Counter()
    for v in product(range(2), range(2), *([range(3)]*7)):
        if sum(v)!=9: continue
        m = dict(zip(ORDER,v))
        partial = {z for z in QUAD if m[z]==1}
        if not any(partial<=set(t) for t in marks):continue
        witness = obstruction(m)
        rows.append(''.join(map(str,v))+'\t'+'\t'.join(map(str,witness)))
        counts[witness[0]]+=1
    assert counts=={'line':120,'degree':170}
    print('Total:',sum(counts.values()),'line:',counts['line'],'unequal degrees:',counts['degree'],'remaining: 0')
    if path: Path(path).write_bytes(('\n'.join(rows)+'\n').encode('ascii'))
if __name__=='__main__':main(*sys.argv[1:])
