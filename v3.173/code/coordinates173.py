"""Verify the five-record table by rational coordinates, without enumerating flats.

A split is represented in K^5 / K1 by four successive differences.
After projection we normalize the first two coordinates to (x,1) or (1,0).
The two remaining entries are the heights for centers a and b, respectively.
"""
import limit
from collections import Counter
from csv import DictReader
from functools import cache
from itertools import combinations
from pathlib import Path
from sympy import Matrix

ROOT = Path(__file__).resolve().parents[1]
LABELS = tuple('12345') + tuple(map(''.join, combinations('12345', 2)))
V = {q: Matrix([int(i in q) - int(j in q) for i,j in zip('1234','2345')])
     for q in LABELS}


@cache
def chart(a,b,s=None,t=None):
    # The last two columns are ordered b,a as in (31).
    for u,v in ([(s,t)] if s else combinations(LABELS,2)):
        frame = Matrix.hstack(V[u],V[v],V[b],V[a])
        if frame.det():
            break
    else:
        raise AssertionError('No adapted frame')
    change = frame.inv()
    C = {}
    for i,vector in V.items():
        x,y,r,l = change * vector
        if x or y:
            z = y or x
            C[i] = (x/z,y/z,r/z,l/z)
    return C


def fibers(C,O,j):
    planes = {}
    for i in C:
        planes.setdefault(C[i][:2],[]).append(i)
    for S in planes.values():
        records = [i for i in S if i in O]
        extra = [i for i in S if j[i]]
        yield S,records,extra


def line_cost(a,b,O,w,j):
    C = chart(a,b)
    assert set(O) <= C.keys() and sum(w[i] for i in w if i not in C) == 4
    parts = list(fibers(C,O,j))
    assert 3 <= max(sum(w[i] for i in S) for S,I,X in parts) <= 5
    costs = []
    for k in (2,3):
        # Among points in one fiber plane, equal k-th heights give
        # precisely the lines through the corresponding center.
        if not any(C[x][k]==C[i][k] for S,I,X in parts if len(I)==2
                   for x in X for i in I):
            continue
        for S,I,X in parts:
            if len(I)>1:
                continue
            for x in X:
                on = sum(C[i][k]==C[x][k] for i in I)
                m = sum(j[i] for i in X if C[i][k]==C[x][k])
                costs.append(max(4,(7-2*len(I)-2*on)//m))
    return min(costs,default=99)


def witnesses(a,b,O,w,j):
    for a1,b1 in [(a,b),(b,a)]:
        for S,I,X in fibers(chart(a1,b1),O,j):
            if I:
                continue
            for s in X:
                if w[s]!=1:
                    continue
                C = chart(a1,b1,s,O[0])
                assert all(C[i][1]==1 for i in O)
                r = {i:C[i][2] for i in O}
                l = {i:C[i][3] for i in O}
                for z in sorted(set(r.values())):
                    T = [i for i in O if r[i]==z]
                    if len(T)==3:
                        for ell in sorted({l[i] for i in T}):
                            P = [i for i in O if l[i]==ell]
                            if len(P)==2 and set(P)<=set(T):
                                yield ('triple',a1,b1,s,z,T,ell,P,'-')
                    if len(T)==2:
                        for Z,P,Y in fibers(C,O,j):
                            if len(P)!=2 or not set(T).isdisjoint(P):
                                continue
                            for x in Y:
                                if all(r[i]!=C[x][2] and l[i]!=C[x][3] for i in P):
                                    yield ('disjoint',a1,b1,s,z,T,'-',P,x)


def rows(rel):
    with (ROOT/rel).open(encoding='ascii',newline='') as source:
        return list(DictReader(source,delimiter='\t'))


def compute():
    entries = rows('data/five172.tsv')
    new = rows('results/five173.tsv')
    assert len(entries)==len(new)==5166
    out = ['profile\tobserved\tmethod\ta\tb\ts\tz\tT\tell\tP\tx']
    counts = Counter()
    available = Counter()
    for old,row in zip(entries,new,strict=True):
        p,o = old['profile'],old['observed']
        bound = int(old['bound172'])
        method = '-'
        if bound>4:
            w = dict(zip(LABELS,map(int,p),strict=True))
            O = o.split(',')
            a,b = [i for i in w if w[i]>=2 and i not in O]
            assert w[a]==w[b]==2 and Matrix.hstack(*(V[i] for i in O)).rank()==4
            j = {i:w[i]-2*(i in O) for i in w}
            cost = line_cost(a,b,O,w,j)
            if cost<bound:
                method,bound = 'line',cost
            elif bound>8:
                assert bound==10
                options = list(witnesses(a,b,O,w,j))
                methods = frozenset(v[0] for v in options)
                assert methods
                available[methods] += 1
                if len(methods)==2:
                    assert (p,o)==('200002121122212','1,14,24,34,45')
                    assert ('disjoint','25','12','13',-1,['24','45'],'-',['1','34'],'15') in options
                # Record the triple witness first in the unique overlap.
                method,a1,b1,s,z,T,ell,P,x = min(options, key=lambda v:v[0]!='triple')
                bound = 9
                out.append('\t'.join([p,o,method,a1,b1,s,str(z),','.join(T),
                                      str(ell),','.join(P),x]))
        assert row == dict(profile=p,observed=o,bound172=old['bound172'],
                           bound173=str(bound),method=method)
        counts[method] += 1
    assert counts == {'-':3888,'line':1264,'triple':11,'disjoint':3}
    assert available == {frozenset(['triple']):10, frozenset(['disjoint']):3,
                         frozenset(['triple','disjoint']):1}
    return '\n'.join(out)+'\n'


if __name__ == '__main__':
    assert compute().encode('ascii') == (ROOT/'results/witnesses173.tsv').read_bytes()
    print('Rational coordinates reproduce all 5166 bounds and 1264 line improvements.')
    print('Adapted frames verify 14 witnesses: 11 triple and 3 disjoint.')
    print('Eligible methods: 10 triple only, 3 disjoint only, 1 both.')
