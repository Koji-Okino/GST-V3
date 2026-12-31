"""Use all twelve congruences and the surviving tables, without a motion assumption."""
import limit
from pathlib import Path
import csv
from collections import Counter
from itertools import combinations
from math import gcd
from functools import reduce
import contacts

root=Path(__file__).resolve().parents[1]/'results'
def table(name):
    with (root/name).open('r',encoding='ascii',newline='') as inp:
        return list(csv.DictReader(inp,delimiter='\t'))

def det(a,b,c):
    return sum(a[k]*(b[(k+1)%3]*c[(k+2)%3]-b[(k+2)%3]*c[(k+1)%3]) for k in range(3))
def dot(a,b):
    return sum(x*y for x,y in zip(a,b))
def planes():
    blocks='1 2 12 13 14 15 23 24 25 34 35 45'.split()
    dirs={name:tuple(int((j in s)!=('5' in s)) for j in '1234')
          for name,s in zip('ABFGHIJKLMNO',blocks,strict=True)}
    normals=set()
    for rows in combinations(dirs.values(),3):
        v=[(-1)**i*det(*(a[:i]+a[i+1:] for a in rows)) for i in range(4)]
        g=gcd(*v)
        if not g:continue
        if next(a for a in v if a)<0:g=-g
        normals.add(tuple(x//g for x in v))
    def mask(v):
        return ''.join(y for y,e in dirs.items() if dot(v,e)==0)
    assert len(normals)==len(set(map(mask,normals)))==45
    assert max(abs(z) for v in normals for z in v)<=2
    weight=lambda s:sum(1+int(y in 'FHIJLNO') for y in s)
    rows=[(0,0,0,1),(0,0,1,0),(0,0,1,-1),(0,-1,1,0),(-1,0,0,1),
          (0,-1,1,1),(0,-1,1,-1),(-1,0,1,1),(-1,0,-1,1),(1,-1,0,-1),(1,-1,1,0)]
    assert tuple(map(mask,rows))==contacts.planes
    assert [weight(mask(y)) for y in rows]==[9]*5+[8]*6
    assert all(weight(mask(v))<=9 for v in normals)
    s=contacts.system('112222222')
    assert s['marks']==['G1','K1','M1']
    assert s['cap']=={y:1+int(y in 'FHIJLNO') for y in 'ABFHIJLNOQZPSWV'}
    gone={c+y for c in 'GKM' for y in s['cap'] if (c+'1',y) not in s['key']}
    assert gone=={'GP','KQ','MZ','MS'} and s['n']==41
    print('45 planes by independent triples. Eleven row masks, full degree capacities, 41 contacts.')
    print('Degrees of full products:',sorted(Counter(weight(mask(v)) for v in normals).items()))

def supports():
    rows=table('cones.tsv')
    raw=table('assignments.tsv')
    common=table('common116.tsv')
    assert len(raw)==4588 and len(rows)==1161 and len(common)==154
    key=lambda r:tuple(r[k] for k in ('flag','G','K','M'))
    assert [key(t) for t in raw if t['test']=='retain']==[key(t) for t in rows]
    assert sum(t['test']=='zero' for t in raw)==16
    assert all(not set(t[c])&set('ABFHIJLNO') for t in raw if t['test']=='zero' for c in 'GKM')
    def hits(c,ys):
        return {j for j,t in enumerate(rows,1) if set(ys).intersection(t[c])}
    base={int(t['cone_id']) for t in common}
    assert len(base)==154 and all(key(t)==key(rows[int(t['cone_id'])-1]) for t in common)
    assert base==hits('M','N')==hits('M','O')==reduce(set.intersection,(hits('M',y) for y in 'FHJNO'))
    print('M NO -> all of FHJNO:',len(base))
    for c,ys,targets,n in [('G','IL','N',368),('M','AB','IL',248),('G','F','BNO',548),('M','HJ','F',342)]:
        lhs=hits(c,ys)
        assert len(lhs)==n and lhs<=hits(c,targets)
        print(c,ys,'-> any of',targets,len(lhs))
    assert [len({frozenset(t[c])&set('ABFHIJLNO') for t in rows}) for c in 'GKM']==[16,16,13]
    known=set()
    survivors=set(range(1,len(rows)+1))-base
    for ys in ['NO','IL','AB','F','HJ']:
        assert all(not hits(c,ys)&survivors for c in 'GKM' if c==('G' if ys in ('IL','F') else 'M'))
        known.update(ys)
        for c in 'GKM':survivors-=hits(c,ys)
        actual=[' '.join(sorted({''.join(y for y in rows[j-1][c] if y in set('ABFHIJLNO')) or '-' for j in survivors})) for c in 'GKM']
        expected={'NO':(58,['- ABFJ','- ABFH','- ABIL AL BI FHJ']),'IL':(30,['- ABFJ','- ABFH','- FHJ']),
                  'AB':(8,['-','-','FHJ']),'F':(0,['','','']),'HJ':(0,['','',''])}
        assert (len(survivors),actual)==expected[ys]
        print('Constant',ys,'remaining nonzero rows',len(survivors),actual)
    assert known==set('ABFHIJLNO')
if __name__=='__main__':
    planes()
    supports()
