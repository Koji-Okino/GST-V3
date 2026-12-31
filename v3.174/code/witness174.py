"""Read 18 certificates independently, using integer minors and incidence ranks."""
import limit
from csv import DictReader
from collections import Counter
from itertools import combinations
from fractions import Fraction
from pathlib import Path
from functools import cache
from sympy import Matrix
root=Path(__file__).resolve().parents[1]/'results'
def rows(name):
    return list(DictReader((root/name).read_text().splitlines(),delimiter='\t'))
labels=list('12345')+[''.join(x) for x in combinations('12345',2)]
vectors={i:[int(k in i)-int('5' in i) for k in '1234'] for i in labels}
@cache
def rk(*args):
    return Matrix([vectors[i] for i in args]).rank()
@cache
def minor(*args):
    return int(Matrix([vectors[i] for i in args]).det())
def heights(i,s):
    # Cramer's rule for the last two coordinates normalized by the second.
    t=O[0]
    den=minor(s,i,b,a)
    return (Fraction(minor(s,t,i,a),den),Fraction(minor(s,t,b,i),den))
def delta(i,s):
    return tuple(r-l for r,l in zip(heights(i,s),heights(x,s)))
def flat(u,v):
    return u[0]*v[1]==u[1]*v[0]
def key(r):
    return r['profile'],r['observed'],r['method']
def items(k):
    return set(cert[k].split(','))
changed={key(r):(int(r['bound173']),int(r['bound174'])) for r in rows('five174.tsv')
         if r['bound173']!=r['bound174']}
witnesses=rows('witnesses174.tsv')
assert set(changed)=={key(c) for c in witnesses} and len(witnesses)==18
counts=Counter()
for cert in witnesses:
    (profile,o,method)=key(cert)
    old,new=changed[key(cert)]
    counts[method,old,new]+=1
    O=o.split(',')
    a,b,s,x,t=(cert[k] for k in ('a','b','s','x','t'))
    w=dict(zip(labels,map(int,profile),strict=True))
    assert len(O)==len(set(O))==5 and rk(*O)==4
    assert set(O)|{a,b}=={i for i in w if w[i]>=2}
    assert w[a]==w[b]==2 and sum(w[i] for i in labels if rk(a,b,i)==2)==4
    assert all(rk(a,b,i)==3 for i in O)
    assert max(sum(w[i] for i in w if rk(a,b,i)==3 and rk(a,b,j,i)==3)
               for j in w if rk(a,b,j)==3)>=4
    for v in items('s')|({t} if t!='-' else set()):
        assert w[v]==1 and all(minor(a,b,v,i) for i in O)
    if x!='-':
        I=items('I')
        assert w[x]>2*(x in O) and rk(a,b,x)==3
        assert len(I)==2 and I=={i for i in O if rk(a,b,x,i)==3}
        shared=sum(any(rk(i,x,c)==2 for i in I) for c in (a,b))
    if method=='line':
        S=items('s')
        assert len(S)==3 and rk(*S)==2 and rk(a,b,*S)==3
        assert all(rk(i,j,c)==3 for i,j in combinations(S,2) for c in (a,b))
        e=4-(shared if x!='-' else 0)
        assert new==2*e and 3*(new+1)>4+5*e
        continue
    assert old==9 and new==8 and not shared
    J=items('J')
    assert all(delta(i,s)!=(0,0) for i in O)
    assert len(J)==3 and {i for i in O if flat(delta(i,s),delta(min(J),s))}==J
    if method=='direction':
        assert len(J&I)<=1
        continue
    T=items('T')
    h={i:heights(i,t) for i in O}
    assert T=={i for i in O if h[i][0]==h[min(T)][0]}
    assert all(all(delta(i,t)) for i in I)
    if method=='triple':
        assert len(T)==3 and len(T&I)<=1
        assert any(len(S)==2 and S<=T for S in [{i for i in O if h[i][1]==h[j][1]}
                                                          for j in T])
    else:
        assert method=='pair' and len(T)==2 and not T&I
        assert h[min(T)][0]==heights(x,t)[0]
for k in sorted(counts):
    print(*k,counts[k])
print('All 18 certificates checked in the quotient basis relative to label 5.')
