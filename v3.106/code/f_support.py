"""Necessary signs for a persistent double root of F. Python 3, standard library only.

Usage: python f_support.py path/to/survivors.txt [output.tsv]
No enumerator from an earlier version is imported.
"""
import limit
from collections import Counter
from functools import lru_cache
from math import prod
from pathlib import Path
from sys import argv

# name: finite product (q denotes t-q), linear combination of x,y,z,w,
# coefficient of the subtracted moment, orientation of the affine cofactor.
TABLE = {
    'u': ('qGHLNO', (1,0,0,0), 1,-1),
    'v': ('qIJKNO', (0,1,0,0), 1,-1),
    'r': ('qHIKLO', (1,1,0,1), 2,-1),
    's': ('qGIJLN', (1,1,1,0), 2,-1),
    'c': ('qHIJN',  (1,0,1,0), 1, 1),
    'd': ('qHJLO',  (0,1,0,1), 1, 1),
    'U': ('HIJLGK', (1,1,0,0), 1,-1),
    'V': ('HJNOGK', (0,0,1,1), 1, 1),
    'X': ('HINOG',  (1,0,1,1), 2, 1),
    'Y': ('JLNOK',  (0,1,1,1), 2, 1),
    'P': ('IJLOG',  (0,0,1,0), 1, 1),
    'Q': ('HILNK',  (0,0,0,1), 1, 1),
}
DIR = {
    'A':(1,0,0,0), 'B':(0,1,0,0), 'G':(1,0,1,0), 'K':(0,1,0,1),
    'q':(1,1,0,0), 'I':(0,1,1,1), 'L':(1,0,1,1),
    'N':(1,1,0,1), 'O':(1,1,1,0),
}

def sign(x):
    return (x>0)-(x<0)

def dots(a,b):
    return sum(x*y for x,y in zip(a,b))

@lru_cache(None)
def lists(n):
    rising = [tuple(sign(2*j-i) for j in range(n)) for i in range(-1,2*n)]
    general = set(rising) | {tuple(-x for x in w) for w in rising} | {(0,)*n}
    quadratics = {tuple(x*y for x,y in zip(a,b)) for a in rising for b in rising}
    return {'monic':rising, 'any':sorted(general), 'quad':sorted(quadratics)}

def singleton_rows(e, s):
    # Normalize the value T f to 4*s by positive scaling.
    # The only breakpoints of the second moment are 0, 2*s, 4*s.
    return sorted({tuple(sign(4*s*dots(e,v)-m*y) for _,v,m,_ in TABLE.values())
                   for y in range(-5,6)})

@lru_cache(None)
def assignments(order):
    n = len(order)
    idx = order.index
    def value(word, i):
        return prod(sign(i-j) for j,b in enumerate(order) if b in word)

    if value('AIO',idx('q')) != value('BLN',idx('q')):
        return []

    def f(i,c):
        if c in 'GLIO':
            return value('ABFHKN',i)
        if c in 'KN':
            return value('ABFGJO',i)
        if c in 'Aq':
            return -value('BHJLN',i)
        assert c == 'B'
        return -value('AHIJO',i)
    fs = [f(i,c) for i,c in enumerate(order)]
    assert all(fs)

    # Bit j represents the j-th sign list of the relevant affine polynomial.
    opts = {name:lists(n)['monic' if name in 'uvrsUV' else 'any'] for name in TABLE}
    masks = {}
    for name,(word,vec,mul,orientation) in TABLE.items():
        for i,c in enumerate(order):
            if c in word and c!='q':
                continue
            coefficient = dots(vec,DIR[c])-mul
            if c in 'AB' or (c=='q' and c in word):
                coefficient = 1
            assert coefficient != 0
            at = value(word.replace('q','') if c=='q' else word,i)
            assert at != 0
            for s in (-1,0,1):
                need = sign(coefficient)*orientation*at*s
                masks[name,i,s] = sum(1<<j for j,w in enumerate(opts[name]) if w[i]==need)

    single = {}
    for c in 'AB':
        for s in (-1,0,1):
            rows = singleton_rows(DIR[c],s*fs[idx(c)])
            single[c,s] = [{h:masks[h,idx(c),v] for h,v in zip(TABLE,rr)} for rr in rows]

    out = []
    for T in lists(n)['quad']:
        if T[idx('G')]*T[idx('K')] == 0:
            continue
        choices = {h:(1<<len(opts[h]))-1 for h in TABLE}
        for i,c in enumerate(order):
            if c in 'AB':
                continue
            for h in TABLE:
                if c not in TABLE[h][0]:
                    choices[h] &= masks[h,i,T[i]*fs[i]]
        if not all(choices.values()):
            continue
        for delta in (-1,0,1):
            # The signs of the first six numerators divided by t-q
            # at q all coincide, including their possible simultaneous zero.
            trial = choices.copy()
            for h in 'uvrscd':
                trial[h] &= masks[h,idx('q'),delta]
            if not all(trial.values()):
                continue
            for ia,ca in enumerate(single['A',T[idx('A')]]):
                left = {h:trial[h]&ca[h] for h in TABLE}
                if not all(left.values()):
                    continue
                for ib,cb in enumerate(single['B',T[idx('B')]]):
                    if all(left[h]&cb[h] for h in TABLE):
                        out.append((T,delta,ia,ib))
    return out

def main(source,output=None):
    data = Path(source).read_text(encoding='ascii').splitlines()
    assert len(data)==48
    rec = []
    passed = Counter()
    placements = 0
    rows = set()
    kept = Counter()
    for row,line in enumerate(data,1):
        prof,word = line.split()
        assert prof=='110002122212122'
        first,last = word.upper().split('M')
        walk = last+first
        if walk.index('K')<walk.index('G'):
            walk = walk[::-1]
        assert set(walk)<=set('AGKBILNO')
        assert all(walk.count(m)==1 for m in 'AGKB')
        assert all(walk.count(m) in (0,2) for m in 'ILNO')
        for gap in range(len(walk)+1):
            placements+=1
            order = walk[:gap]+'q'+walk[gap:]
            key = ''.join(m for m in order if m in 'AGKBq')
            rr = assignments(order)
            if not rr:
                continue
            rows.add(row)
            kept[key]+=1
            passed[key]+=len(rr)
            for T,delta,ia,ib in rr:
                assert T[order.index('q')]==T[order.index('G')]==T[order.index('K')]==1
                assert delta==(-1 if key in ('qAGKB','AGKBq') else 1)
                rec.append((row,gap,order,key,''.join('0+-'[v]for v in T),delta,ia,ib))

    assert placements==384 and len(rows)==30 and len(rec)==212
    assert kept=={'qAGKB':16,'AGKBq':16,'BqAGK':2,'GKBqA':2}
    assert passed=={'qAGKB':96,'AGKBq':96,'BqAGK':10,'GKBqA':10}
    print('Input rows:',len(data),'placements:',placements)
    print('Surviving rows:',len(rows),'placements:',sum(kept.values()),'sign choices:',len(rec))
    print('Placements:',dict(sorted(kept.items())))
    print('Sign choices:',dict(sorted(passed.items())))
    print('Row numbers:',sorted(rows))
    print('Orders:',sorted({r[2] for r in rec}))
    if output is not None:
        lines=['row\tgap\torder\tfive_marks\tT\tdelta\tindex_A\tindex_B']
        lines+=['\t'.join(map(str,r))for r in rec]
        Path(output).write_bytes(('\n'.join(lines)+'\n').encode('ascii'))

if __name__=='__main__':
    main(*argv[1:])
