"""Verify the finite hypotheses of the height arguments and recompute all bounds."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from collections import Counter
from csv import DictReader
from functools import cache
from itertools import combinations
from sys import argv
from sympy import Matrix

base = Path(__file__).resolve().parents[1]
def read(name):
    with (base/'data'/name).open(encoding='ascii') as handle:
        return list(DictReader(handle,delimiter='\t'))
def output(name, head, rows):
    raw = ''.join('\t'.join(map(str,row))+'\n' for row in [head]+rows).encode('ascii')
    path = base/'results'/name
    if argv[1:] == ['--write']:
        path.write_bytes(raw)
    assert path.read_bytes() == raw

labels = '12345'
splits = list(labels)+[''.join(p) for p in combinations(labels,2)]
# Indicator vector in the quotient by constants, using the fifth value as origin.
v = {s:Matrix([int(i in s)-int('5' in s) for i in '1234']) for s in splits}
def mat(*p):
    return Matrix.hstack(*(v[s] for s in p))
@cache
def rank(p):
    return mat(*p).rank()
def rk(*p):
    return rank(tuple(sorted(set(p))))
def key(row):
    return row['profile'],row['observed']

def geometry(row):
    w = dict(zip(splits,map(int,row['profile']),strict=True))
    O = row['observed'].split(',')
    a,b = [s for s in splits if w[s]>=2 and s not in O]
    S = [s for s in splits if w[s]==1]
    assert w[a]==w[b]==2 and rk(*O)==4
    assert all(rk(a,b,s)==3 for s in O)
    assert sum(w[s] for s in splits if rk(a,b,s)==2)==4
    assert max(sum(w[t] for t in splits if rk(a,b,s,t)==3)
               for s in splits if rk(a,b,s)==3)>=8
    planes = {s:[i for i in O if rk(a,b,s,i)==3] for s in S}
    return O,a,b,S,planes

def two_planes(row,mode):
    O,a,b,S,planes = geometry(row)
    for x in S:
        I=planes[x]
        if len(I)!=2 or any(rk(x,c,i)<3 for i in I for c in [a,b]):
            continue
        external = [i for i in O if i not in I]
        basis = mat(x,external[0],b,a).inv()
        def heights(i):
            z,u,r,l = basis*v[i]
            return Matrix([r/u,l/u])
        for s in S:
            if len(planes[s]) != (1 if mode=='linear' else 0):
                continue
            delta=[heights(i)-heights(s) for i in external if i not in planes[s]]
            if mode=='linear':
                if Matrix.hstack(*delta).rank()==2 or any((r==0)!=(l==0) for r,l in delta):
                    return a,b,x,s,','.join(I),planes[s][0]
            else:
                both=sum(r==l==0 for r,l in delta)
                either=sum(r*l==0 for r,l in delta)
                if 2*either>5-2*both:
                    return a,b,x,s,','.join(I),str(both)+','+str(either)
    raise AssertionError(key(row))

def triples(row):
    O,a,b,S,planes=geometry(row)
    x,s,k=[row[t] for t in ('x','s','k')]
    assert len({x,s,k})==3 and all(i in S and not planes[i] for i in (x,s,k))
    assert rk(x,s,k)==2 and rk(a,x,s)==rk(b,x,s)==3 and rk(a,b,x,s)==3
    for T in combinations(O,3):
        for W in combinations(O,3):
            if len(set(T)&set(W))!=2:
                continue
            if all({i for i in O if rk(x,c,*R,i)==3}==set(R)
                   and rk(x,c,*R)==3 for c,R in [(a,T),(b,W)]):
                return a,b,x,s,','.join(T),','.join(W)
    raise AssertionError(key(row))

if __name__=='__main__':
    old=read('five175.tsv')
    eight=read('eight175.tsv')
    assert len(old)==len(set(map(key,old)))==5166
    profiles=set(r['profile'] for r in old)
    expected={(p,','.join(sorted(o))) for p in profiles for o in combinations(
        [i for i,w in zip(splits,p,strict=True) if int(w)>=2],5)}
    assert len(profiles)==196 and expected==set(map(key,old))
    assert list(map(key,eight))==[key(r) for r in old if r['bound175']=='8']
    assert len(eight)==16
    new=[]; details=[]; keep=[]
    for row in old:
        n=int(row['bound175'])
        bound=n
        mode='-'
        if row['method']=='mixed':
            assert n==7
            mode,bound='linear',6
            info=two_planes(row,mode)
        elif n==8:
            j=list(map(key,eight)).index(key(row))
            w=eight[j]
            O,a,b,S,planes=geometry(w)
            assert [a,b]==[w['a'],w['b']]
            if j in (1,2,3):
                mode,bound='matching',7
                info=two_planes(w,mode)
            elif j in (4,5):
                mode,bound='triples',7
                info=triples(w)
            elif j>=8:
                mode,bound='three-tests',7
                # The coordinate tables for these eight cases are checked by extra176.py.
                info=(a,b,'-','-','index',str(j))
            else:
                assert w['method']=='collinear'
                triple = [w[i] for i in ('x','s','k')]
                assert len(set(triple))==3 and rk(*triple)==2
                assert all(i in S and not planes[i] for i in triple)
                assert rk(a,b,*triple)==3
                keep.append(list(w.values()))
        if n!=bound:
            details.append((*key(row),mode,*info))
        new.append((*key(row),n,bound,mode))
    low={r.split()[0] for r in (base/'data/minimum163.txt').read_text().splitlines()}
    assert len(low)==14 and Counter(r[3] for r in new if r[0] in low)=={1:183,2:39,4:562}
    counts=Counter(r[3] for r in new)
    moves=Counter(r[4] for r in new if r[2]!=r[3])
    assert counts=={1:1135,2:404,4:2423,5:392,6:583,7:226,8:3}
    assert moves=={'linear':21,'matching':3,'triples':2,'three-tests':8}
    assert len(keep)==3 and len(details)==34
    output('five176.tsv','profile observed bound175 bound176 method'.split(),new)
    output('witnesses176.tsv','profile observed method a b x s data1 data2'.split(),details)
    output('eight176.tsv',list(eight[0]),keep)
    print('196 profiles, 5166 choices, 784 at real multiplicity two.')
    print('Upper bounds',sorted(counts.items()))
    print('Improvements',sorted(moves.items()))
    print('Three retained cases', [r[0] for r in keep])
