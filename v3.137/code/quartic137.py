"""Direct fourth-weight identity in all 29 original variables, integers only."""
import limit
from collections import Counter
from itertools import combinations_with_replacement as multisets
from math import gcd
from cubic137 import data
import cubic135 as c
import long137

V = [list(range(1,12)),[*range(30,36),*range(40,44)],list(range(50,54)),list(range(60,64))]
weight = {j:r for r,J in enumerate(V,1) for j in J}
def space():
    return ({m for m in multisets(V[0],4)}
            |{(a,b,j) for a,b in multisets(V[0],2) for j in V[1]}
            |set(multisets(V[1],2))
            |{(a,b) for a in V[0] for b in V[2]}
            |{(j,) for j in V[3]})

def basic():
    tests,n,h=c.start('AGkbMi','I',5)
    assert (n,h)==(11,6)
    return tests+list(long137.build())

def verify(tests, verbose=False):
    record=data('quartic137')
    w=record['word']
    assert w=='AGkbMi' and [2,w,'I'] in data('orders136')
    A,B=tests[::2],tests[1::2]
    for j,group in enumerate(tests):
        for f in group:
            assert f and all(sum(weight[i] for i in m)==1+j//2 for m in f)
    def item(groups,d,i):
        assert type(d)is int and type(i)is int and 1<=d<=4 and 0<=i<len(groups[d-1])
        return groups[d-1][i]
    residual=Counter()
    selected=[]
    pos,eq=record['positive'],record['equations']
    assert pos and len(set(str(t[:-1]) for t in pos))==len(pos)
    assert len(set(str(t[:-1]) for t in eq))==len(eq)
    assert gcd(*(t[-1] for t in pos+eq))==1
    def use(f,a):
        assert f and type(a)is int and a
        residual.update(c.scl(a,f))
        selected.append(f)
    for group,a in pos:
        assert a>0 and sum(d for d,i in group)==4
        use(c.mul(*(item(A,d,i) for d,i in group)),a)
    for d,i,m,a in eq:
        assert m==sorted(m) and all(type(j)is int for j in m)
        assert sum(weight[j] for j in m)==4-d
        use(c.mul(item(B,d,i),{tuple(m):1}),a)
    basis=space()
    assert set(residual)<=basis and len(basis)==1764
    assert not any(residual[m] for m in basis)
    if verbose:
        print('AGkbMi I agKBm',*map(len,tests))
        print('Strict products by partition',sorted(Counter(tuple(d for d,i in g) for g,a in pos).items()))
        print('Equations by weight',sorted(Counter(t[0] for t in eq).items()))
        print('Selected A4 indices',[i for g,a in pos for d,i in g if d==4])
        print('Positive, equality, total',len(pos),len(eq),len(selected))
        print('Maximum weight digits',max(len(str(abs(t[-1]))) for t in pos+eq))
        print('Zero coefficients in the full weight-four space',len(basis))
    return selected

if __name__=='__main__':
    verify(basic(),True)
