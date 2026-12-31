"""Enumerate the low-degree split profiles, then compare the full TSV."""
import limit
from functools import lru_cache
from itertools import combinations, combinations_with_replacement, permutations, product
from pathlib import Path

V = tuple(range(5))
pairs = tuple(combinations(V, 2))
splits = tuple((i,) for i in V) + pairs
actions = [tuple(splits.index(tuple(sorted(p[i] for i in s))) for s in splits)
           for p in permutations(V)]
planes = set()
for normal in [(1, -1, 0, 0, 0), (1, 1, -1, -1, 0), (1, -1, -1, -1, 2)]:
    assert sum(normal) == 0
    for h in permutations(normal):
        planes.add(tuple(i for i, s in enumerate(splits) if sum(h[k] for k in s) == 0))
assert len(planes) == 45

@lru_cache(None)
def graphs(E, parity):
    # The parity of 2 w_ij does not depend on a. Canonicalize e first.
    result = []
    for edges in combinations_with_replacement(pairs, E):
        r = tuple(sum(i in s for s in edges) for i in V)
        e = tuple(edges.count(s) for s in pairs)
        if any((r[i]+r[j]-v+parity) % 2 for (i,j),v in zip(pairs,e)):
            continue
        if any(tuple(e[k-5] for k in p[5:]) < e for p in actions):
            continue
        result.append((r, e))
    return result

def profiles(n, d, A, b, E):
    out = set()
    for r, e in graphs(E, (n-d) % 2):
        for marks in combinations_with_replacement(V, A):
            a = tuple(marks.count(i) for i in V)
            W = [3*A+2*b-4*n-3*a[i]+r[i] for i in V]
            w2 = [n-d+a[i]+a[j]+W[i]+W[j]-v for (i,j),v in zip(pairs,e)]
            assert all(v % 2 == 0 for v in w2)
            if min(w2) < 0:
                continue
            w = tuple(v//2 for v in w2)
            assert sum(w) == b
            for ij, v in zip(pairs, e):
                assert n == v + sum(k for s,k in zip(splits,a+w)
                                    if len(set(ij) & set(s)) != 1)
            out.add(min(tuple((a+w)[i] for i in p) for p in actions))
    return sorted(out)

def passes(t):
    a, w = t[:5], t[5:]
    if not sum(a):
        return True
    for x in product(*(range(v+1) for v in a)):
        y = tuple(u-v for u,v in zip(a,x))
        missing = {}
        for ij, v in zip(pairs, w):
            i,j = ij
            if v:
                if any(2*(z[i]+z[j]) > v or sum(z)-z[i]-z[j] > v
                       for z in (x,y)):
                    break
            else:
                target = {(2 if h in ij else -1)*sign
                          for sign,z in [(1,x),(-1,y)] for h in V if z[h]}
                if len(target) != 1:
                    break
                missing[ij] = target.pop()
        else:
            if all(not set(s) & set(u) or missing[s] != missing[u]
                   for s,u in combinations(missing,2)):
                return True
    return False

def extra(n,b,t):
    a, w = t[:5], dict(zip(pairs,t[5:]))
    e = {ij:n-sum(v for s,v in zip(splits,t) if len(set(ij)&set(s))!=1)
         for ij in pairs}
    assert min(e.values()) >= 0
    for c in V:
        i,j,k,l = [q for q in V if q != c]
        weights = sorted([w[i,j]+w[k,l],w[i,k]+w[j,l],w[i,l]+w[j,k]])
        if all(c in ij or not v for ij,v in e.items()):
            assert len(set(weights)) == 1
            if weights[0] % 2:
                return 1
        if b == 2*n and sum(a) == a[c] == 1 and weights in ([2,2,2],[2,3,3]):
            return 2
        if b == 2*n and sum(a) == a[c] == 2 and all(c not in ij or v == 2
                                                     for ij,v in w.items()):
            return 3
    return 0

expected = [(3,0,0),(1,0,0),(10,0,0),
            (12,3,3),(11,2,2),(8,1,1),(57,8,2),(45,7,7),(184,22,9),
            (21,3,3),(23,5,5),(10,3,3),(2,2,2),(115,12,3),(85,9,9),
            (32,4,4),(364,38,12),(207,24,24),(845,94,0)]
rows = ['g\tn\tA\tprofile']
totals = []
print('g n A b E degrees planes signs final')
removed = [0]*4
for g in (3,4,5):
    for n in range(g, 4*g-5, 3):
        d = (7*n-g)//3
        for A in range(d-2*n, g-1):
            b = d-A
            E = 10*n-6*A-4*b
            U = profiles(n, d, A, b, E)
            H = [t for t in U if all(sum(t[i] for i in h) <= n for h in planes)]
            S = [t for t in H if b < 2*n or passes(t)]
            totals.append((len(U),len(H),len(S)))
            F = []
            for t in S:
                j = extra(n,b,t)
                removed[j] += 1
                if j == 0:
                    F.append(t)
            print(g,n,A,b,E,*totals[-1],len(F))
            for t in F:
                assert max(t) < 10
                rows.append(f'{g}\t{n}\t{A}\t'+''.join(map(str,t)))
assert totals == expected
assert removed == [76,4,5,4]
assert len(rows) == 1+14+62
data = ('\n'.join(rows)+'\n').encode('ascii')
assert data == (Path(__file__).resolve().parents[1]/'results/low173.tsv').read_bytes()
print('45 planes. Final counts at gaps 3, 4, 5 are 0, 14, 62.')
