"""Reconstruct local data and generate the tab-separated certificates."""
from tests116 import *
from heights116 import check
from pathlib import Path
from math import gcd

splits=labels[:9]
flip=dict(zip('ABFGHIJKLMNOQZPSWV','BAFKJLHGIMONPSQZVW'))
swap=[2,1,3,5,4,8,9,6,7,11,10]
perm=[key.index((dict(G1='K1',K1='G1',M1='M1')[c],flip[y])) for c,y in key]
def reflect(f,tr):
    return (tuple(sum(1<<(swap[i]-1) for i in inds(u)) for u in f),
            tuple(tuple(frozenset(flip[y] for y in d) for d in tr[i]) for i in (1,0,2)))
def profile(tr,i):
    return ''.join(y for y in splits if y in tr[i][0]) or '-'
def special(f,tr,C):
    m=profile(tr,2)
    if m in ('H','HIN'):
        f,tr=reflect(f,tr)
        C=[tuple(v[k] for k in perm) for v in C]
    def same(a,b=Z):
        assert all(dot(v,dotrow(a-b))==0 for v in C)
    def above(a,b=Z):
        values=[dot(v,dotrow(a-b)) for v in C]
        assert min(values)>=0 and max(values)>0
    if m in ('H','J'):
        assert text(f,tr) in [('2,10','BI2JLNOQZ',k,'JP') for k in ('AN','AFHLNOSWV')]
        d=s['u']('G1','B')
        above(d)
        for y in 'BJLNOQZ':same(s['u']('G1',y),d)
        same(s['u']('G1','I'),2*d)
        for a in (s['la'],X['J'],X['S'],X['P']):same(a,2*d)
        return 'single:'+m
    if m in ('HIN','JLO'):
        assert text(f,tr)==('2','AFH2I2JLNOQZ','-','JLOPSWV')
        d,e=X['J'],X['L']
        above(e)
        above(d,e)
        for a,b in [(s['la'],d),(X['O'],e),(X['W'],d-e),(X['V'],e),(X['S'],d+e)]:
            same(a,b)
        return 'triple:'+m
    if m=='ABILNO':
        assert not f and not tr[0][0] and not tr[1][0]
        assert not tr[2][1]&set(splits)
        d=X['N']
        above(d)
        for y in 'ABILNOWV':same(X[y],d)
        for y in 'FHJQZPS':same(X[y])
        same(s['la'],-d)
        return 'six'
    return 'retain'
def main(data):
    raw={(f,tr) for f,L in data.items() for tr in L}
    assert len(raw)==4588 and {reflect(f,tr) for f,tr in raw}==raw
    rows=[]
    kept=[]
    counts=Counter()
    for f,L in data.items():
        for tr in L:
            C=make(f,tuple(a for a,b in tr))
            why=test(f,tr,C)
            if why=='keep':
                why=special(f,tr,C)
                if why=='retain': kept.append((f,tr,C))
            counts[why.split(':')[0]]+=1
            rows.append((*text(f,tr),str(len(C)),why))
    print('Counts',sorted(counts.items()))
    assert counts==dict(zero=16,infeasible=14,planeG=653,planeK=593,planeM=187,
                        deriv=1651,scaleG=30,scaleK=30,LonlyG=12,LonlyK=12,coef=207,
                        single=4,triple=2,six=16,retain=1161)
    refl={(f,tr):set(C) for f,tr,C in kept}
    for f,tr,C in kept:
        assert {tuple(v[k] for k in perm) for v in C}==refl[reflect(f,tr)]
    fl=set(f for f,tr,C in kept)
    supports={(f,tuple(a for a,b in tr)) for f,tr,C in kept}
    pats={tuple(profile(tr,i) for i in range(3)) for f,tr,C in kept}
    V=sorted({v for f,tr,C in kept for v in C})
    assert (len(fl),len(supports),len(pats),len(V))==(36,298,71,431)
    assert all(gcd(*v)==1 for v in V)
    print('Flags by length',sorted(Counter(map(len,fl)).items()))
    print('Joint supports',len(supports),'split profiles',len(pats),'distinct rays',len(V))
    for i,p in enumerate(marks):
        t=Counter(profile(tr,i) for f,tr,C in kept)
        print(p,len(t),sorted(t.items()))
    for f,tr,C in kept:
        g,k,m=[tr[i][0] for i in range(3)]
        assert ('F' in m)==('H' in m)==('J' in m)
        assert ('N' in m)==('O' in m)
        assert 'N' not in m or set('FHJ')<=m
        assert ('A' not in m or 'L' in m) and ('B' not in m or 'I' in m)
        assert ('I' in g)==('N' in g)
        assert 'I' not in g or set('FJ')<=g
        assert 'L' not in g or set('FHIJN')<=g
        assert 'A' not in g or set('FJ')<=g
        assert 'F' not in g or 'J' in g
    check(kept)
    def output(filename,header,data):
        lines=['\t'.join(map(str,a)) for a in [header]+sorted(data)]
        Path(filename).write_bytes(('\n'.join(lines)+'\n').encode('ascii'))
    output('assignments.tsv',('flag','G','K','M','rays','test'),rows)
    output('rays.tsv',tuple(p[0]+y for p,y in key),V)
    idx={v:i+1 for i,v in enumerate(V)}
    output('cones.tsv',('flag','G','K','M','ray_ids'),[(*text(f,tr),','.join(map(str,sorted(idx[v] for v in C)))) for f,tr,C in kept])
    print('Table and ray indices verified.')
if __name__=='__main__':main(generate())
