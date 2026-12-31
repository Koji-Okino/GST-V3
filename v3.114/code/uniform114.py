"""Stationary A. Equal coefficient orders on the eleven projections."""
import limit
from collections import Counter
from itertools import product
from sympy import Matrix
from contacts import system, dirs, dot, dotrow, planes, res
from local import span
from templates114 import check_template

def coordinate(s, row, label):
    return dot(row, dotrow(s['x'][label]))

def supports(s, p, eq, rank):
    key=s['key']
    active=[c[0]==p for c,y in key]
    restricted=[[x if a else 0 for x,a in zip(row,active)] for row in eq]
    assert Matrix(eq+restricted).rank()==rank
    subset=dict(s,eq=eq+[v for a,v in zip(active,s['U'].values()) if not a])
    rays,_,_=dirs(subset)
    pts=list(rays.values())
    masks=[frozenset(y for (c,y),x in zip(key,v) if x) for v in pts]
    unions={frozenset()}
    for m in masks:
        unions|={m|g for g in unions}
    if p!='M':
        assert all('B' in f for f in masks)
    else:
        order=''.join(y for (c,y),a in zip(key,active) if a)
        assert order=='BFHIJLNOQPWV'
        tracked=[tuple(x for x,a in zip(v,active) if a) for v in pts]
        assert tracked==sorted(set(tracked)) and len(tracked)==7
        print('Primitive M rays in lexicographic order:',order)
        for i,v in enumerate(tracked):
            print(i,*v)
        for i,word in enumerate(('FHJQP','FHJNO','BIQW')):
            assert tracked[i]==tuple(int(y in word) for y in order)
        assert [i for i,m in enumerate(masks) if 'B' not in m]==[0,1]
        for i,v in enumerate(pts[:2]):
            assert tuple(coordinate(s,v,y) for y in s['labels']) == (0,1,1,0,1,0,i,i,1-i,1,1-i,1,0,0)
            assert dot(v,dotrow(s['la']))==1+i
    return pts,masks,unions

def multiplicities(s,p,v):
    lab=s['labels']
    opts=[range(1,1+s['cap'][y]) if y in v else (0,1) if (p+'1',y) not in s['U'] else (0,) for y in lab]
    for values in product(*opts):
        d=dict(zip(lab,values))
        d.update(A=0,G=int(p=='G'),K=int(p=='K'),M=int(p=='M'))
        d['-']=0
        a=[sum(d[x] for x in q+r) for q,r in zip(planes,res)]
        if any(span(sum(1<<j for j,h in enumerate(a) if h>k))>>i&1 for i,k in enumerate(a)):
            yield None
        else:
            yield d

def run():
    s=system('012222222')
    assert s['labels']=='BFHIJLNOQZPSWV'
    eq=s['eq']+[v-s['top'][0] for v in s['top'][1:]]
    rank=Matrix(eq).rank()
    assert (len(s['key']),len(s['eq']),rank)==(50,31,27)
    print('Columns, rows, augmented rank:',len(s['key']),len(s['eq']),rank)
    for p in 'GKM':
        pts,masks,unions=supports(s,p,eq,rank)
        tally=Counter()
        possible=set()
        for v in unions:
            if 'B' not in v: continue
            tally['supports']+=1
            pool={i for i,m in enumerate(masks) if m<=v}
            for d in multiplicities(s,p,v):
                tally['tuples']+=1
                if d is None:continue
                tally['survive']+=1
                possible|=pool
                if p=='G':
                    assert not set('HLQ')&v
                elif p=='K':
                    assert set('FIJLO')<=v
                elif pool<={0,3}:
                    for i in pool:
                        x=lambda y:coordinate(s,pts[i],y)
                        assert x('V')==2*x('B') and x('O')==x('B') and x('L')==x('N')==0
                    tally['V']+=1
                elif all(d[y]==2 for y in 'FJOLN'):
                    assert d['I']==1 and d['B']==1 and d['H']==2
                    tally['T']+=1
                elif all(d[y]>0 for y in 'BFHIJNOQZW'):
                    assert check_template('40',d)==40
                    tally['case40']+=1
                else:
                    assert pool=={2} and v==set('BIQW')
                    t=pts[2]
                    assert tuple(coordinate(s,t,y) for y in s['labels'])==(1,0,0,1,0,0,0,0,1,1,0,-1,1,0)
                    assert dot(t,dotrow(s['la']))==-1
                    tally['left']+=1
        if p=='G':
            assert possible=={0,1,6}
            for i in possible:
                u=lambda y: dot(pts[i],dotrow(s['u']('G1',y)))
                assert u('B')==u('O') and u('F')==u('J')
                assert u('N')==u('I')==u('Z')==u('W')
        print(p,'rays',len(pts),'unions',len(unions),dict(sorted(tally.items())))
        if p=='M':
            print('v3.113 case 40 degree checks:',tally['case40'])
            assert tally==dict(supports=40,tuples=10184,survive=34,V=8,T=2,case40=18,left=6)
if __name__=='__main__':
    run()
