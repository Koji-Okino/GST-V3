"""Incidences for five improvements from seven to six."""
from pathlib import Path
from runpy import run_path
from csv import DictReader
from sympy import Matrix
from functools import cache
code = Path(__file__).resolve().parent
run_path(str(code/'limit.py'))
with (code.parent/'data/seven178.tsv').open(encoding='ascii') as f:
    rows = list(DictReader(f,delimiter='\t'))
labels = '1 2 3 4 5 12 13 14 15 23 24 25 34 35 45'.split()
def v(s):
    return Matrix([int(k in s)-int('5' in s) for k in '1234'])
def mat(*a):
    return Matrix.hstack(*map(v,a))
@cache
def flat(*a):
    M=mat(*a)
    assert M.rank()==len(a)
    return {i for i in labels if M.row_join(v(i)).rank()==len(a)}
def data(num,a,b):
    row=rows[num-1]
    assert (row['id'],row['a'],row['b'],row['bound'])==(str(num),a,b,'7')
    w=dict(zip(labels,map(int,row['profile']),strict=True))
    O=set(row['observed'].split(','))
    J={i for i in w if w[i]==1}
    assert len(O)==5 and len(J)==4 and sum(w.values())==18
    assert all(w[i]==2 for i in O|{a,b})
    assert mat(*O).rank()==4 and sum(w[i] for i in flat(a,b))==4
    return O,J
for i,a,b,p,q in [(45,'14','15','12','13'),(46,'12','13','14','15')]:
    O,J=data(i,a,b)
    assert O=={'1',p,q,'24','25'} and J=={'23','45','34','35'}
    assert flat(a,b,'23')&O=={'1'}
    M=mat('1',p,b,a).inv()
    H=[]
    for m in [p,q,'24','25','34','35']:
        _,u,r,l=M*v(m)
        assert u
        H.append((r/u,l/u))
    assert H==[(0,0),(1,1),(0,1),(1,0),(1,0),(0,1)]
    print(i,'four planes, degree 4 versus a multiple of 3')
for i,x,s,I,a,b,T,U in [
    (35,'14','35','1 34','13','25','1 15 24','1 24 34'),
    (40,'15','35','1 34','12','25','1 14 24','1 24 34'),
    (50,'15','13','1 45','14','23','2 35 45','1 2 45')]:
    O,J=data(i,a,b)
    I,T,U=map(lambda t:set(t.split()),[I,T,U])
    assert x in J and s in J
    assert flat(a,b,x)&O==I and not flat(a,b,s)&O
    assert len(I)==2 and not (flat(a,x)|flat(b,x))&I
    assert len(T)==len(U)==3 and len(O-(T|U))==1
    for c,d,N in [(a,b,T),(b,a,U)]:
        plane=flat(c,s,sorted(N)[0]) if mat(c,s,sorted(N)[0]).rank()==3 else next(
            flat(c,s,j) for j in sorted(N) if mat(c,s,j).rank()==3)
        assert O&plane==N and not {d,x}&plane
    print(i,'two unaligned inner records, two distinct triples')
