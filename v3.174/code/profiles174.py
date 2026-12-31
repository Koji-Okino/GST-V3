"""Recompute the old profile filters and the new real quartic tests.
Rows of profiles174.tsv give a first exclusion stage and pair, or pass.
The residual edge parity is that of n-d on every triangle.
"""
import limit
from itertools import combinations,product,combinations_with_replacement,permutations
from pathlib import Path
from functools import lru_cache
from collections import Counter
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
    result = []
    for mask in range(16):
        cut = tuple(((mask>>i)^(mask>>j)^parity)&1 for i,j in pairs)
        if (E-sum(cut))%2 or E<sum(cut):
            continue
        for edges in combinations_with_replacement(range(10), (E-sum(cut))//2):
            e = tuple(v+2*edges.count(q) for q,v in enumerate(cut))
            if any(tuple(e[k-5] for k in p[5:]) < e for p in actions):
                continue
            r = tuple(sum(v for pair,v in zip(pairs,e) if i in pair) for i in V)
            result.append((r,e))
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


def quartic(n,t):
    a=t[:5]
    delta=2*n-sum(t[5:])
    assert delta>=0
    # Return the first failed stage and a witnessing pair, ordered by label.
    for stage in ('degree','outside','odd'):
        for ij,w in zip(pairs,t[5:]):
            x=sum(a[i] for i in ij)
            y=sum(a)-x
            j=delta+w
            oddout=any(a[i]%2 for i in V if i not in ij)
            if stage=='degree':
                fail=max(2*x,y)>2*j and (w>0 or delta%2 or (x>0 and y>0))
            if stage=='outside':
                fail=x==j and w%2 and oddout
            if stage=='odd':
                fail=j%2 and x==j and w%2
            if fail:
                return stage,''.join(str(i+1) for i in ij)
    return 'pass','-'

base=Path(__file__).resolve().parents[1]
rows=['g\tn\tA\tprofile\tstage\tpair']
old=['g\tn\tA\tprofile']
stats=[]
print('g n A b E degrees planes signs old degree outside odd')
for g,N in [(4,(4,7,10)),(5,(5,8,11,14)),(6,(12,15))]:
    for n in N:
        d=(7*n-g)//3
        lo=d-2*n
        hi=g-2 if g<6 else lo+g
        for A in range(lo,hi+1):
            b=d-A
            E=10*n-6*A-4*b
            assert E==2*(lo+g-A) and 0<=E<=12
            U=profiles(n,d,A,b,E)
            H=[t for t in U if all(sum(t[i] for i in h)<=n for h in planes)]
            S=[t for t in H if b<2*n or passes(t)]
            F=[t for t in S if not extra(n,b,t)]
            c=Counter()
            for t in F:
                assert max(t)<10
                row=f'{g}\t{n}\t{A}\t'+''.join(map(str,t))
                if g<6:
                    old.append(row)
                stage,witness=quartic(n,t)
                rows.append(row+'\t'+stage+'\t'+witness)
                c[stage]+=1
            counts=(len(F),len(F)-c['degree'],c['odd']+c['pass'],c['pass'])
            print(g,n,A,b,E,len(U),len(H),len(S),*counts)
            stats.append((g,n,*counts))
assert len(old)==77
assert len(rows)==976
assert ('\n'.join(old)+'\n').encode()==(base/'data/low173.tsv').read_bytes()
assert ('\n'.join(rows)+'\n').encode()==(base/'results/profiles174.tsv').read_bytes()
print('g n old degree outside odd')
for g,n in sorted({(v[0],v[1]) for v in stats}):
    row=[sum(r[k] for r in stats if r[:2]==(g,n)) for k in range(2,6)]
    print(g,n,*row)
assert [sum(r[-1] for r in stats if r[0]==g) for g in (4,5,6)]==[13,40,615]
assert [sum(r[-1] for r in stats if r[1]==n) for n in (12,15)]==[242,373]
