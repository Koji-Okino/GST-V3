"""Exact coordinates for the new nonic recovery bounds."""
import limit
from collections import Counter
from csv import DictReader
from functools import cache
from itertools import combinations
from pathlib import Path
from sympy import Matrix

ROOT = Path(__file__).resolve().parents[1]
labels = tuple('12345') + tuple(map(''.join, combinations('12345',2)))
V = {q: Matrix([int(i in q)-int(j in q) for i,j in zip('1234','2345')])
     for q in labels}


@cache
def chart(a,b,s=None,t=None):
    for u,v in ([(s,t)] if s else combinations(labels,2)):
        M = Matrix.hstack(V[u],V[v],V[b],V[a])
        if M.det():
            break
    else:
        raise AssertionError('No adapted frame')
    inv = M.inv()
    C = {}
    for i,vector in V.items():
        x,y,r,l = inv * vector
        if x or y:
            z = y or x
            C[i] = (x/z,y/z,r/z,l/z)
    return C


def verify(w,O,old):
    a,b = [i for i in labels if w[i]>=2 and i not in O]
    C = chart(a,b)
    assert w[a]==w[b]==2 and set(O)<=C.keys()
    assert sum(w[i] for i in labels if i not in C)==4
    assert Matrix.hstack(*(V[i] for i in O)).rank()==4
    parts = {}
    for i in C:
        parts.setdefault(C[i][:2],[]).append(i)
    assert 4<=max(sum(w[i] for i in S) for S in parts.values())<=5
    simple,doubles,triple = [],[],None
    for S in parts.values():
        I = [i for i in O if i in S]
        X = [i for i in S if w[i]>2*(i in O)]
        if len(I)==2:
            doubles.extend((x,I) for x in X)
        if I:
            continue
        assert all(w[i]==1 for i in X)
        simple.extend(X)
        if len(X)==3 and Matrix.hstack(*(V[i] for i in X)).rank()==2:
            assert all(len({C[i][k] for i in X})==3 for k in (2,3))
            triple = X
    if triple:
        if old==7:
            for x,I in doubles:
                if all(any(C[i][k]==C[x][k] for i in I) for k in (2,3)):
                    return 4,'line',a,b,triple,x,I,[],[],[]
            for x,I in doubles:
                if any(C[i][k]==C[x][k] for i in I for k in (2,3)):
                    return 6,'line',a,b,triple,x,I,[],[],[]
            raise AssertionError('Missing reductions')
        return 8,'line',a,b,triple,'-',[],[],[],[]
    if old==7:
        return None
    for x,I in doubles:
        assert all(C[i][k]!=C[x][k] for i in I for k in (2,3))
        for s in simple:
            M = chart(a,b,s,O[0])
            assert all(M[i][1]==1 for i in O+[x])
            D = {i:(M[i][2]-M[x][2],M[i][3]-M[x][3]) for i in O}
            for r,l in D.values():
                if not (r or l):
                    continue
                J = [i for i,(u,v) in D.items() if (u or v) and r*v==l*u]
                if len(J)!=3 or (0,0) in D.values():
                    continue
                if len(set(I)&set(J))<=1:
                    return 8,'direction',a,b,[s],x,I,J,[],[]
                for a1,b1 in ((a,b),(b,a)):
                    for t in simple:
                        N = chart(a1,b1,t,O[0])
                        assert all(N[i][1]==1 for i in O+[x])
                        for j in O:
                            T = [i for i in O if N[i][2]==N[j][2]]
                            P = [i for i in O if N[i][3]==N[j][3]]
                            if (len(T)==3 and len(P)==2 and set(P)<=set(T)
                                    and len(set(T)&set(I))<=1):
                                return 8,'triple',a1,b1,[s],x,I,J,[t],T
                            if (len(T)==2 and set(T).isdisjoint(I)
                                    and N[x][2]==N[j][2]):
                                return 8,'pair',a1,b1,[s],x,I,J,[t],T
    raise AssertionError('Missing certificate')


def compute():
    with (ROOT/'data/five173.tsv').open(encoding='ascii',newline='') as f:
        entries = list(DictReader(f,delimiter='\t'))
    assert len(entries)==5166
    out = ['profile\tobserved\tbound173\tbound174\tmethod']
    cert = ['profile\tobserved\tmethod\ta\tb\ts\tx\tI\tJ\tt\tT']
    moves,total = Counter(),Counter()
    for row in entries:
        p,o = row['profile'],row['observed']
        old = new = int(row['bound173'])
        method = '-'
        w = dict(zip(labels,map(int,p),strict=True))
        if old in (7,9):
            ans = verify(w,o.split(','),old)
            if ans:
                new,method,*data = ans
                moves[old,new,method] += 1
                names = [v if isinstance(v,str) else ','.join(v) or '-' for v in data]
                cert.append('\t'.join([p,o,method]+names))
        total[new] += 1
        out.append('\t'.join([p,o,str(old),str(new),method]))
    for k,v in sorted(moves.items()):
        print(*k,v)
    print('Bounds',*sorted(total))
    print('Counts',*(total[k] for k in sorted(total)))
    assert moves=={(7,4,"line"):3,(7,6,"line"):1,(9,8,"line"):2,
                   (9,8,"direction"):2,(9,8,"pair"):2,(9,8,"triple"):8}
    assert total=={1:1135,2:404,4:2236,5:411,6:681,7:179,8:120}
    return {'five174':'\n'.join(out)+'\n','witnesses174':'\n'.join(cert)+'\n'}


if __name__=='__main__':
    for name,table in compute().items():
        assert (ROOT/'results'/(name+'.tsv')).read_bytes()==table.encode('ascii')
