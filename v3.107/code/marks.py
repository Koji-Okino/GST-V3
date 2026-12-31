"""Stationary evaluation cones for the five saturated planes, all arithmetic integral."""
import limit
import csv
import json
from functools import lru_cache
from itertools import combinations
from math import gcd
from heights import ROOT, ORDER, E, D, planes, degree
from pencil_check import det
from transfer import rows

P = tuple(p for p in planes if degree(p)==9)
assert P == ('ABFGJO','ABFHKN','ABFILM','AHIJO','BHJLN')
BASIS = ((1,0,0),(0,1,0),(0,0,1))
ZERO = (0,0,0)


def inputs47():
    data = (ROOT/'results/remaining47.tsv').read_text('ascii').splitlines()
    for r in csv.DictReader(data,delimiter='\t'):
        assert r['decision']=='retained'
        yield int(r['epsilon']),r['motion_'+ORDER],r['full']


def marks(ep,w):
    m = dict.fromkeys(E,0) | dict(zip(ORDER,map(int,w),strict=True))
    labels = tuple(y for y in ORDER if m[y])
    roots = []
    for x in E:
        count = D[x]-m[x]-ep*(x=='F')
        if x=='F':
            count = min(count,1)
        if sum(x not in p for p in P)>=2:
            roots.extend(x+str(j+1) for j in range(count))
    return labels,tuple(roots),tuple(m[y] for y in labels)


def dot(a,b):
    return sum(x*y for x,y in zip(a,b,strict=True))


def primitive(t):
    div = gcd(*t)
    return tuple(x//div for x in t) if div else t


def cross(a,b):
    x,y,z = a
    i,j,k = b
    return primitive((y*k-z*j,z*i-x*k,x*j-y*i))


def pivots(A,n):
    # List every independent set C of columns. Keep one invertible row minor.
    for size in range(min(len(A),n)+1):
        for C in combinations(range(n),size):
            for I in combinations(range(len(A)),size):
                M = [[A[i][j] for j in C] for i in I]
                d = det(M)
                if d:
                    yield C,I,M,d
                    break


def solve(M,d,b):
    # Twice the solution by Cramer's rule. All pivot determinants divide two.
    assert 2%d == 0
    return [2*det([r[:j]+[t]+r[j+1:] for r,t in zip(M,b,strict=True)])//d
            for j in range(len(M))]


@lru_cache(None)
def local(x,labels,solo):
    # The chosen two minima among 0,1,2 have been subtracted.
    J = [i for i,p in enumerate(P) if x not in p]
    e = [ZERO]*5
    e[solo],e[3],e[4] = BASIS
    A = [[int(y in P[i])-int(y in P[J[0]]) for y in labels] for i in J[1:]]
    B = [tuple(u-v for u,v in zip(e[J[0]],e[i])) for i in J[1:]]
    n = len(labels)
    vertices,vertical = set(),set()
    for C,I,M,d in pivots(A,n):
        # Basic solution u = L*q/2. R*q=0 checks every remaining equation.
        L = [ZERO]*n
        vals = [solve(M,d,[B[i][j] for i in I]) for j in range(3)]
        for j,t in zip(C,zip(*vals),strict=True):
            L[j]=t
        R = tuple(tuple(dot(a,c)-2*b for c,b in zip(zip(*L),r))
                  for a,r in zip(A,B))
        vertices.add((tuple(L),R))
        # Positive dependencies, one column of the support distinguished.
        if solo==0:
            for col in range(n):
                if col in C:
                    continue
                v = [0]*n
                v[col]=2
                for j,t in zip(C,solve(M,d,[-A[i][col] for i in I]),strict=True):
                    v[j]=t
                if min(v)>=0 and all(dot(a,v)==0 for a in A):
                    vertical.add(primitive(tuple(v)))
    return sorted(vertices), sorted(vertical)


def rays(labels,roots,quota):
    # A column records E0-Ej for j=1..4, then all u in mark-major order.
    n = len(labels)
    kinds = sorted(set(m[0] for m in roots))
    result = set()
    for k,r in enumerate(roots):
        for v in local(r[0],labels,0)[1]:
            result.add((0,)*(4+n*k)+v+(0,)*(n*(len(roots)-1-k)))
    for solo in range(3):
        pieces = {x:local(x,labels,solo)[0] for x in kinds}
        axes = set(BASIS)
        for pieces_x in pieces.values():
            for L,R in pieces_x:
                axes.update(primitive(t) for t in L+R if t!=ZERO)
        directions = {cross(a,b) for a in axes for b in axes}
        for q in directions:
            if q==ZERO or q[0]<0:
                continue
            e = [0]*5
            e[solo],e[3],e[4]=q
            first = tuple(2*(e[0]-v) for v in e[1:])
            bins = {}
            for x in kinds:
                options = set()
                for L,R in pieces[x]:
                    if any(dot(r,q) for r in R):
                        continue
                    v = tuple(dot(t,q) for t in L)
                    if min(v)>=0:
                        options.add(v)
                if not options:
                    break
                bins[x]=options
            else:
                def visit(k,room,partial):
                    if k==len(roots):
                        result.add(primitive(partial))
                        return
                    for u in bins[roots[k][0]]:
                        new = tuple(a-(b>0) for a,b in zip(room,u))
                        if min(new)>=0:
                            visit(k+1,new,partial+u)
                visit(0,quota,first)
    return sorted(result)


def system47(ep,w,f):
    labels,roots,quota = marks(ep,w)
    vectors = rays(labels,roots,quota)
    names,rules = rows(ep,w,f)
    tags = list(P[1:])+[x+'.'+y for x in roots for y in labels]
    eq = {}
    for k,t in enumerate(tags):
        if k<4:
            L = [int(x==P[0])-int(x==P[k+1]) for x in names]
        else:
            L = [int(x==t[-1]) for x in names]
        eq[t] = L+[v[k] if k<4 else -v[k] for v in vectors]
    return labels,roots,vectors,names,rules,eq


def verify(ep,w,f,record):
    labels,roots,vectors,names,rules,eq = system47(ep,w,f)
    n = len(names)
    if 'height' in record:
        u,z = record['height'],record['rays']
        assert set(u)==set(names) and len(z)==len(vectors)
        x = [u[i] for i in names]+z
        assert all(type(t)==int and t>=0 for t in x)
        for tag,a in rules.items():
            assert dot(a[:-1],x[:n])>=a[-1],(w,tag)
        for tag,a in eq.items():
            assert dot(a,x)==0,(w,tag)
        status='retained'
    else:
        v = [0]*(n+len(vectors))
        b = 0
        for tag,m in record['inequality'].items():
            assert type(m)==int and m>0
            a = rules[tag]
            b+=m*a[-1]
            for i,t in enumerate(a[:-1]):
                v[i]+=m*t
        for tag,m in record['equality'].items():
            assert type(m)==int
            v = [t+m*a for t,a in zip(v,eq[tag],strict=True)]
        assert b>0 and not any(v[:n]) and max(v[n:],default=0)<=0,w
        status='excluded'
    return status,len(vectors)


def main():
    import sys
    from collections import Counter
    from pathlib import Path
    if len(sys.argv) not in (1,3):
        raise SystemExit('Usage: python -B code/marks.py [DECISIONS.tsv REMAINING.tsv]')
    data = json.loads((ROOT/'data/marks.json').read_text('ascii'))
    lines = ['epsilon\tmotion_'+ORDER+'\tfull\tdecision\tcolumns']
    tally = Counter()
    counts = []
    for ep,w,f in inputs47():
        status,count = verify(ep,w,f,data.pop(w))
        counts.append(count)
        lines.append('\t'.join(map(str,[ep,w,f,status,count])))
        tally[ep,len(f),status]+=1
    assert not data and len(lines)==48
    assert (min(counts),max(counts),sum(counts))==(37,59,2200)
    print('47 vectors, 2200 local cone generators, range 37 to 59.')
    for e,r,a,b in ((0,3,5,4),(0,4,8,14),(1,3,2,10),(1,4,2,2)):
        assert tally[e,r,'excluded']==a and tally[e,r,'retained']==b
        print('epsilon',e,'full',r,'excluded',a,'retained',b)
    keep = [lines[0]]+[s for s in lines[1:] if s.split('\t')[3]=='retained']
    assert len(keep)==31
    for i,(stem,t) in enumerate([('marks',lines),('remaining30',keep)],1):
        out=('\n'.join(t)+'\n').encode('ascii')
        if len(sys.argv)==3:
            Path(sys.argv[i]).write_bytes(out)
        else:
            assert out==(ROOT/'results'/(stem+'.tsv')).read_bytes()
    print('Verified 17 contradictions and 30 feasible assignments over the integers.')


if __name__=='__main__':
    main()
