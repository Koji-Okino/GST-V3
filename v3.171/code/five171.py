"""Bounds for all five-record choices. No coordinates of roots are sampled."""
import limit
from collections import Counter, defaultdict
from itertools import combinations
from pathlib import Path
from csv import DictReader
from math import comb, prod

root = Path(__file__).resolve().parents[1]
labels = '1 2 3 4 5 12 13 14 15 23 24 25 34 35 45'.split()
V = {s: tuple(int(i in s)-int('5' in s) for i in '1234') for s in labels}

def det(M):
    if len(M)==1:
        return M[0][0]
    return sum((-1)**j*x*det([v[:j]+v[j+1:] for v in M[1:]])
               for j,x in enumerate(M[0]) if x)

def independent(S):
    return any(det([[V[s][k] for k in cols] for s in S])
               for cols in combinations(range(4), len(S)))

def flat(S):
    return frozenset(q for q in labels if not independent([*S,q]))

lines = {e: flat(e) for e in combinations(labels,2)}
planes = {flat(S) for S in combinations(labels,3) if independent(S)}
assert len(set(lines.values()))==55 and len(planes)==45

def data(w,O,a,b):
    L = lines[tuple(sorted((a,b), key=labels.index))]
    n = 9-sum(w.get(t,0) for t in L)
    m = len(O-L)
    extra, low = [], 0
    for Z in planes:
        if not {a,b}<=Z:
            continue
        X = Z-L
        low = max(low, sum(w.get(t,0) for t in X))
        for s in X & set(w):
            j = w[s]-2*int(s in O)
            if j:
                extra.append((s,j,len(X&O)))
    assert set(s for s,j,k in extra)=={s for s in set(w)-L if w[s]>2*int(s in O)}
    assert len(extra)==len({s for s,j,k in extra})
    assert 3<=low<=n<=m<=5 and m in (4,5)
    if sum(j for s,j,o in extra)<3:
        assert (n,m,low,w[a],w[b])==(3,5,3,3,3)
    if n == m:
        assert (n,w[a],w[b]) == (5,2,2)
    return n,m,low,sorted(extra)

def fixed(w,O,a,b,r,m,extra):
    # A third missing heavy split gives a sixth record.
    bounds = [comb(r-2*o,2) for s,j,o in extra if j>=2]
    # At a cubic center the other missing factor may be recovered outright.
    for u,v in ((a,b),(b,a)):
        if 2*(9-w[u])-r < 2*m and 9-w[u]-r==w[v]:
            bounds.append(1)
    cost = max(2*(9-w[s])-r for s in (a,b))
    need = min(3, max(0,cost-2*m+1))
    sizes = sorted(r-2*o for s,j,o in extra if j==1)
    if len(sizes)>=need:
        bounds.append(prod(sizes[:need]))
    assert bounds and min(bounds)>0
    return min(bounds)

def rules(w,O,a,b):
    n,m,low,extra = data(w,O,a,b)
    costs = {}
    for r in range(low,min(n,m-1)+1):
        costs[r] = fixed(w,O,a,b,r,m,extra)
    if n==m:
        assert n==5 and w[a]==w[b]==2
        cand = [(12-4*o-2*int(s in O))//j for s,j,o in extra if j<5-2*o]
        # Group residual splits that project to the same height from u.
        for Z in planes:
            if not {a,b}<=Z:
                continue
            X={s for s,j,o in extra if s in Z}
            o=len(Z&O)
            for u in (a,b):
                for x in X:
                    J=lines[tuple(sorted((u,x), key=labels.index))]
                    l=len(J&O)
                    k=sum(w[s]-2*int(s in O) for s in X&J)
                    if X-J or any(2+5-2*o+2*l+sum(w.get(t,0) for t in W-J)>9
                                  for W in planes if J<W and W!=Z):
                        cand.append((12-4*o-2*l)//k)
        if not cand:
            return None
        costs[5] = min(cand)
    assert set(costs)==set(range(low,n+1))
    return max(costs.values()),a,b,n,m,low,tuple(costs.get(i,0) for i in (3,4,5))

def profiles():
    with (root/'results/choices170.tsv').open(encoding='ascii',newline='') as f:
        rows=list(DictReader(f,delimiter='\t'))
    old={(q['profile'],q['observed']) for q in rows}
    assert len(rows)==len(old)==2016 and all(q['bound170']=='1' for q in rows)
    profiles=sorted({p for p,o in old})
    assert len(profiles)==196
    for p in profiles:
        w={s:int(c) for s,c in zip(labels,p,strict=True) if c!='0'}
        heavy=sorted(s for s in w if w[s]>=2)
        assert sum(w.values())==18 and 7<=len(heavy)<=9 and max(w.values())<=3
        assert all(len(z & set(heavy))<=4 for z in planes)
        assert all((p,','.join(q)) in old for q in combinations(heavy,6))
        yield p,w,heavy

def table():
    minimum={t.split()[0] for t in (root/'data/minimum163.txt').read_text('ascii').splitlines()}
    assert len(minimum)==14
    lines=['profile\tobserved\ta\tb\tN\tm\tlower\tr3\tr4\tr5\tbound']
    counts=defaultdict(Counter)
    trials = 0
    for p,w,heavy in profiles():
        for ob in combinations(heavy,5):
            O=frozenset(ob)
            routes=[rules(w,O,i,j) for i,j in combinations(sorted(set(heavy)-O),2)]
            trials += len(routes)
            have=[z for z in routes if z]
            assert have
            best,a,b,n,m,low,R=min(have)
            lines.append('\t'.join(map(str,(p,','.join(ob),a,b,n,m,low,*R,best))))
            counts[str(len(heavy))][best]+=1
            counts['all'][best]+=1
            if p in minimum:
                counts['minimum'][best]+=1
    assert trials == 8820
    print('55 lines, 45 planes and 8820 observation and center choices verified.')
    assert len(lines)==5167
    assert counts['all']=={1:1135,2:385,4:1159,6:1781,8:509,12:197}
    assert counts['minimum']=={1:183,2:24,4:334,6:243}
    print('Bounds 1 2 4 6 8 12 and total')
    for k in ('7','8','9','all','minimum'):
        print(k,*(counts[k][i] for i in (1,2,4,6,8,12)),sum(counts[k].values()))
    return '\n'.join(lines)+'\n'

if __name__=='__main__':
    assert table().encode('ascii')==(root/'results/five171.tsv').read_bytes()
