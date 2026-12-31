"""Enumerate the movement counts for ten moving roots. No existence test."""
import limit
from itertools import combinations,product
from functools import cache
from pathlib import Path
from collections import Counter
from csv import DictReader
import sys
import sympy as sp
ROOT=Path(__file__).resolve().parents[1]
O='ABFHIJLNO'
Q=O[2:]
blocks=[(1,),(2,)]+list(combinations(range(1,6),2))
E={x:tuple(int((i in p)!=(5 in p)) for i in range(1,5))
   for x,p in zip('ABFGHIJKLMNO',blocks,strict=True)}
@cache
def rank(xs):
    return sp.Matrix([E[x] for x in xs]).rank()
@cache
def plane(xs):
    assert rank(xs)==len(xs)
    return ''.join(y for y in E if rank(xs+y)==len(xs))

def inputs():
    raw=(ROOT/'data/survivors.txt').read_text().splitlines()
    general={''.join(x for x in Q if x in w.split()[1].upper()) for w in raw}
    assert len(raw)==48 and general=={'','I','L','N','O','IL','IO','LN','NO'}
    records=list(DictReader((ROOT/'results/f_assignments.tsv').read_text().splitlines(),delimiter='\t'))
    double={''.join(x for x in Q if x in r['order']) for r in records}
    assert len(records)==212 and double=={'','I','L','N','O','IO','LN'}
    for rec in records:
        w=rec['order']
        assert not w.index('G') < w.index('q') < w.index('K')
        for j,x in enumerate(w):
            if x=='I':assert w[:j].count('O')%2==0
            if x=='O':
                assert w.index('A')<j<w.index('K')
                assert w[:j].count('I')%2==0
        assert w[:w.index('G')].count('O')%2==0
    assert all(rank(''.join(x))==3 for x in combinations(Q,3))
    assert {plane(''.join(p)) for p in combinations(Q,2)
            if len(plane(''.join(p)))>2}=={'BHN','AJO'}
    print('48 orders, 212 assignments, endpoint and partial-root signs verified.')
    return general,double

def test(ep,full,m,part,double):
    if ep and not any(part<=set(y) for y in double):
        return 'sign',''.join(sorted(part))
    s={x:1+int(x in Q)-m[x]-ep*(x=='F') for x in E}
    assert sum(s.values())==9-ep
    centers=[]
    for cd in map(''.join,combinations(full,2)):
        for z in plane(cd):
            if z in cd:continue
            if m[z]:return 'moving',cd+'+'+z
            centers.append(cd)
    if not centers:return 'free',full
    witnesses=[]
    for cd in centers:
        ds={}
        for x in O:
            if x in cd or not m[x] or (ep and x=='F'):continue
            pi=plane(cd+x)
            d=5-sum(s[y] for y in pi)-2*ep*int('F' in pi)
            ds[x]=d
            if ep and (m[x]==1 or len(full)>=4) and d<2*m[x]:
                return 'q',f'{cd} {x} {pi} {d}<{2*m[x]}'
        tag=cd+' '+','.join(x+str(d) for x,d in ds.items())
        if ep:
            witnesses.append((tag,None,None))
            continue
        assert len(full)>=4
        ns=set(range(1,7))
        for x,d in ds.items():
            if m[x]==2:
                ns&={2:{1},3:{3},4:{2,4,6}}[d]
            else:
                ns={n for n in ns if n%(2*d)==0}
        if not ns:return 'pencil',tag
        singles=[d for x,d in ds.items() if m[x]==1]
        assert len(singles)==2
        witnesses.append((tag,ns,singles))
    if ep:return 'special',witnesses[0][0]
    for tag,ns,(u,v) in witnesses:
        if min(ns)>u*v:return 'simple',tag
    assert all(ns=={4} and uv==[2,2] for tag,ns,uv in witnesses)
    return 'V4',witnesses[0][0]

def main(path):
    general,double=inputs()
    rows=['epsilon\tmotion_'+O+'\treason\twitness']
    for ep in (0,1):
        counts=Counter()
        for v in product(range(2),range(2),*([range(3)]*7)):
            if sum(v)!=10 or (ep and v[2]!=1):continue
            m=dict.fromkeys(E,0)|dict(zip(O,v))
            part={x for x in Q if m[x]==1 and (not ep or x!='F')}
            if not any(part<=set(y) for y in general):continue
            full=''.join(x for x in Q if m[x]==2)
            reason,w=test(ep,full,m,part,double)
            counts[reason]+=1
            rows.append(f"{ep}\t{''.join(map(str,v))}\t{reason}\t{w}")
        print('epsilon',ep,'total',sum(counts.values()),sorted(counts.items()))
    assert len(rows)==359
    Path(path).write_bytes(('\n'.join(rows)+'\n').encode('ascii'))
if __name__=='__main__':main(sys.argv[1])
