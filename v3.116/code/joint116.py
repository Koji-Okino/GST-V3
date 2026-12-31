"""A second construction of the joint cones for the 4588 given assignments.
Build (11)-(14) directly. Eliminate the equations before imposing pivot
inequalities. Use ranks of active constraints to test adjacency.
"""
import limit
from math import gcd, lcm
from functools import cache
from sympy import Matrix

labels = 'ABFHIJLNOQZPSWV'
key = [(c+'1',y) for c in 'GKM' for y in labels if c+y not in ('GP','KQ','MZ','MS')]
assert len(key)==41
parts = ('ABFGJO','ABFHKN','ABFILM','AHIJO','BHJLN','AJKNOQ',
         'AJLMOZ','BGHNOP','BHIMNS','FHLOW','FIJNV')

def equations():
    u = {(c[0],y):v for (c,y),v in zip(key, Matrix.eye(41).tolist())}
    u = {k:Matrix([v]) for k,v in u.items()}
    zero = Matrix.zeros(1,41)
    x = {y:u.get(('M',y),zero) for y in labels+'GKM'}
    g,k = [{y:x[y]-u[c,y] for y in labels[:9]} for c in 'GK']
    x['Z'] = g['H']+g['I']-g['L']+u['G','Z']
    x['S'] = g['A']+g['F']-g['I']+u['G','S']
    def endpoint(c,y):
        return x[y]-u[c,y]
    lam = g['N']-g['I']+g['H']-g['L']
    eq = [g['J']+g['L']-g['A']-g['F'], k['H']+k['I']-k['B']-k['F'],
          g['A']+g['O']-g['B']-g['N']+g['I']-g['L'],
          k['B']+k['N']-k['A']-k['O']+k['L']-k['I'],
          lam-k['O']+k['L']-k['J']+k['I'],
          endpoint('G','Q')-g['H']+g['N']-g['I'],
          endpoint('K','P')-k['J']+k['O']-k['L'],
          endpoint('G','W')-2*g['A']-g['I']+2*g['L'],
          endpoint('K','W')-k['A']-k['I']-k['J']+k['L']+k['F'],
          endpoint('G','V')-g['B']-g['L']-g['H']+g['I']+g['F'],
          endpoint('K','V')-2*k['B']-k['L']+2*k['I'],
          endpoint('K','S')-k['J']-k['L']+k['I'],
          endpoint('K','Z')-k['B']-k['F']+k['L']]
    tau = [sum((x[y] for y in word),lam if j==2 else zero) for j,word in enumerate(parts)]
    for c in 'GKM':
        eligible = [v-sum((u.get((c,y),zero) for y in word),zero)
                    for v,word in zip(tau,parts) if c not in word]
        eq.extend(w-eligible[0] for w in eligible[1:] if w!=eligible[0])
    E = Matrix.vstack(*eq)
    assert E.shape==(27,41) and E.rank()==13
    return Matrix.vstack(E,*(v-tau[0] for v in tau[1:]))

system = equations()

def primitive(v):
    k = gcd(*v)
    return tuple(int(a)//k for a in v)

def rank(rows):
    pivots = {}
    for row in rows:
        v = row
        for j in range(len(v)):
            x = v[j]
            if x:
                if j not in pivots:
                    pivots[j] = primitive(v)
                    break
                b = pivots[j]
                v = [z*b[j]-x*w for z,w in zip(v,b)]
    return len(pivots)

@cache
def rays(marks,flag,supports):
    assert marks=='GKM'
    take = [j for j,(c,y) in enumerate(key) if y in supports[marks.index(c[0])]]
    n = len(take)+len(flag)
    if n==0:
        return take,[]
    A = system[:,take] if take else Matrix.zeros(37,0)
    for mask in flag:
        # Move the right-hand side of (14) to the left.
        A = A.row_join(Matrix([0]*27 + [((mask>>j)&1)-(mask&1) for j in range(1,11)]))
    # The free coordinates of a nullspace vector are scaled unit vectors.
    echelon,pivot = A.rref()
    free = [j for j in range(n) if j not in pivot]
    d = len(free)
    if not d:
        return take,[]
    seed = []
    for j in free:
        b = [0]*n
        b[j] = 1
        den = lcm(*(echelon[i,j].q for i in range(len(pivot))))
        for i,p in enumerate(pivot):
            b[p] = -echelon[i,j]
        seed.append(primitive([int(t*den) for t in b]))
    V = set(seed)
    coord = list(zip(*seed))
    active = list(free)
    for k in sorted(pivot,key=lambda i:sum(t!=0 for t in coord[i])):
        pos = [v for v in V if v[k]>0]
        neg = [v for v in V if v[k]<0]
        V.difference_update(neg)
        for a in pos:
            for b in neg:
                zeros = [coord[j] for j in active if a[j]==b[j]==0]
                # a+b is in the relative interior of the common face.
                if len(zeros)>=d-2 and rank(zeros)==d-2:
                    V.add(primitive([a[k]*y-b[k]*x for x,y in zip(a,b)]))
        active.append(k)
    assert all(min(v)>=0 and gcd(*v)==1 for v in V)
    return take,sorted(V)

def compare():
    """Compare both methods after constructing all the rays for a support."""
    import core
    import csv
    from collections import Counter
    from pathlib import Path
    assert key==core.key
    tally = Counter()
    checked = set()
    path = Path(__file__).resolve().parents[1]/'results'/'assignments.tsv'
    with path.open(encoding='ascii',newline='') as src:
        data = list(csv.reader(src,delimiter='\t'))[1:]
    for f,g,k,m,count,test in data:
        flag = () if f=='-' else tuple(sum(1<<(int(i)-1) for i in t.split(','))
                                        for t in f.split('/'))
        pat = tuple(frozenset(v)&(set(labels)-set(skip))
                    for v,skip in zip((g,k,m),('P','Q','ZS')))
        a,V = rays('GKM',flag,pat)
        if (flag,pat) not in checked:
            b,W = core.rays('GKM',flag,pat)
            assert a==b and len(V)==len(W) and set(V)==set(W),(f,g,k,m)
            checked.add((flag,pat))
        if test=='infeasible':
            tally[len(V)] += 1
    assert len(data)==4588 and len(checked)==2134
    assert tally=={0:6,1:6,2:2}
    print('Both joint ray sets agree for all 2134 flag and support pairs in 4588 rows.')
    print('Raw ray counts among 14 infeasible rows',sorted(tally.items()))

if __name__=='__main__':
    compare()
