"""Real sign test with unmarked triples, exceptional singletons and the ratio I/Psi."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from collections import Counter
from itertools import combinations, permutations, product
from functools import lru_cache

V = "12345"
P = ["".join(pair) for pair in combinations(V, 2)]
T = list(V) + P
# D=(2,1), X=(3,1), Y=(3,2), B=(1,1), C=(2,2).
# L and U have two disjoint pairs. The first has order two only in U.
# S, W, H are singleton poles of orders 1, 2, 3. R is regular.
# Z is one order of vanishing of the cubic coefficient.
def allocations(n, profile):
    w = dict(zip(T, map(int, profile), strict=True))
    e = {ij: n - sum(w[s] for s in T if len(set(s) & set(ij)) != 1)
         for ij in P}
    assert min(e.values()) >= 0 and sum(e.values()) == 6
    edges = [s for s in P if e[s]]

    packets = {}
    for s in edges:
        for t, k in [('D',1),('X',2),('Y',1)]:
            packets[t+s] = Counter([s]*k)
    for a,b in combinations(edges,2):
        if set(a).isdisjoint(b):
            packets['L'+a+b] = Counter([a,b])
            for i,j in ((a,b),(b,a)):
                packets['U'+i+j] = Counter([i,i,j])
    # Tijk is an unmarked triple. Fhijk is an exceptional singleton
    # isolating h, with the close triple ijk. Its order is one here.
    for a,b,c in combinations(edges,3):
        if len(set(a+b+c))!=3:continue
        tri=''.join(sorted(set(a+b+c)))
        packets['T'+tri]=Counter([a,b,c])
        for i in sorted(set(V)-set(tri)):
            packets['F'+i+tri]=Counter([a,b,c])
    def partition(left, start, q):
        if not left:
            yield q
            return
        for i, (t,need) in enumerate(packets.items()):
            if i >= start and need <= left:
                yield from partition(left-need, i, q+Counter([t]))
    def ordinary(keys, capacity, budget, q):
        if not keys:
            if budget >= 0:
                yield q + Counter({'Z':budget})
            return
        s, *tail = keys
        if len(s) == 2:
            for c in range(min(budget,capacity[s]//2)+1):
                extra = Counter({'C'+s:c, 'B'+s:capacity[s]-2*c})
                yield from ordinary(tail,capacity,budget-c,q+extra)
        else:
            for r in range(min(budget,capacity[s])+1):
                for word in {0:[''],1:['S'],2:['SS','W'],3:['SSS','SW','H']}[capacity[s]-r]:
                    extra = Counter(t+s for t in word+'R'*r)
                    yield from ordinary(tail,capacity,budget-r,q+extra)
    for base in partition(+Counter(e), 0, Counter()):
        rem = w.copy()
        counts = Counter(t[0] for t in base.elements())
        D = counts['D']
        if w['1']==0 and not any(t[0]=='T' and '1' not in t for t in base.elements()):
            continue
        if D < max(1,counts['X'],counts['Y'],counts['L'],counts['U']):
            continue
        for t in base.elements():
            if t[0] in 'DXY':
                rem[t[1:]] -= 2 if t[0]=='Y' else 1
            if t[0]=='F':
                assert all(w[i]==1 for i in V)
                rem[t[1]] -= 1
        if min(rem.values()) < 0:
            continue
        budget = n//3 - 4 + counts['T']+counts['F'] + counts['L'] + counts['U'] - counts['Y']
        for q in ordinary(T, rem, budget, base):
            c = Counter(t[0] for t in q.elements())
            if max(c['C'], c['W']+2*c['H']+c['U']+c['F']) <= D:
                # The upper bound in v3.174 (21) follows on each edge.
                assert all(q['D'+ij] <= min(w[ij],e[ij]) for ij in P)
                yield q

def real_parts(q):
    # Conjugates have identical labels and type. Positive simple poles
    # require at least one intervening sign change.
    pos = sorted(t for t in q if t[0] in 'BCYDXLU')
    other = sorted(t for t in q if t not in pos)
    required = sum(q[t]%2 for t in pos)
    for counts in product(*(range(q[t]%2,q[t]+1,2) for t in other)):
        potential = sum(c for c,t in zip(counts,other) if t[0] in 'SHZT')
        if potential < required:
            continue
        extra = [t for t,c in zip(other,counts) for _ in range(c)]
        def fill(i, slack, word):
            if i == len(pos):
                yield tuple(sorted(word))
                return
            t = pos[i]
            for x in range(0,min(slack,q[t])+1,2):
                yield from fill(i+1,slack-x,word+[t]*(x+q[t]%2))
        yield from fill(0,potential-required,extra)

@lru_cache(None)
def advance(order, sign, symbol):
    t,s = symbol[0], symbol[1:]
    def named(block):
        return ''.join(sorted(block))
    if t == 'Z':
        return order,-sign
    if t in 'SRWH':
        if s != order[0] and s != order[-1]:
            return
        if t == 'W':
            return order,sign
        after = s+order[:0:-1] if s == order[0] else order[-2::-1]+s
        return after,sign if t=='R' else -sign
    if sign != -1:
        return
    a,b = order[:2],order[-2:]
    if t in 'LU':
        if {named(a),named(b)} != {s[:2],s[2:]}:
            return
        if t=='L' or named(a)!=s[:2]:
            a = a[::-1]
        if t=='L' or named(b)!=s[:2]:
            b = b[::-1]
        return a+order[2]+b,1
    if s == named(a):
        pair,triple = a,order[2:]
    elif s == named(b):
        pair,triple = b,order[:3]
    else:
        return
    if t in 'BXY':
        pair = pair[::-1]
    if t in 'BDX':
        triple = triple[::-1]
    return (pair+triple if s == named(a) else triple+pair),1


def step(o,u,psi,t,unique,missing):
    c=t[0];eps=-1 if t[1:2]==o[0] else 1
    if c=='T':
        tri=set(t[1:])
        if u==1:
            if set(o[1:4])!=tri:return
            return o[0]+o[1:4][::-1]+o[-1],-u,-psi
        if missing:return
        if tri==set(o[:3]):return o[:3][::-1]+o[3:],-u,-psi
        if tri==set(o[2:]):return o[:2]+o[2:][::-1],-u,-psi
        return
    if c=='F':
        # The outlier crosses the close triple, which keeps its own order.
        if t[1] not in (o[0],o[-1]):return
        z=o[1:] if eps==-1 else o[:-1]
        out=(set(V)-set(t[1:])).pop()
        if out not in (z[0],z[-1]):return
        z=z[1:]+out if out==z[0] else out+z[:3]
        return (t[1]+z if eps==-1 else z+t[1]),u,psi
    v=advance(o,u,t)
    if not v:return
    if c=='S' and t[1] in unique and (u!=1 or psi!=eps):return
    return *v,(-psi if c in 'SRHBXYU' else psi)
def paths(n,w,uniq,missing):
    anchor='S'+uniq[0]
    pending=Counter(w)
    assert pending[anchor]
    pending[anchor]-=1
    def visit(o,u,psi,hist,goal):
        if len(hist)==len(w):
            if o==goal and (u,psi)==(1,(-1)**(n+1)):
                yield hist
            return
        for t in pending:
            if pending[t]==0:continue
            v=step(o,u,psi,t,uniq,missing)
            if not v:continue
            pending[t]-=1
            yield from visit(*v,hist+[(t,o,u,psi)],goal)
            pending[t]+=1
    for p in permutations(V.replace(uniq[0],'')):
        order=uniq[0]+''.join(p)
        first=advance(order,1,anchor)
        yield from visit(*first,1,[(anchor,order,1,-1)],order[::-1] if n%2 else order)

def search(p,n):
    known=''.join(i for i,a in zip(V,p) if a=='1')
    missing=''.join(i for i,a in zip(V,p) if a=='0')
    assert n==12 and missing in ('','1')
    memo={}; survived=set(); histories=0; total=0; eligible=0
    for q in allocations(n,p):
        total+=1
        tri=[t for t in q.elements() if t[0]=='T']
        exc=[t for t in q.elements() if t[0]=='F']
        assert len(tri)+len(exc)<=1
        if missing: assert tri and missing not in tri[0]
        if exc:assert known=='12345'
        uniq=''.join(i for i in known if not any(t[1]==i for t in exc))
        # In the absence of a missing label, ignore both outsiders at T.
        if tri and not missing: uniq=''.join(i for i in uniq if i in tri[0])
        if any(q['R'+i] for i in uniq):continue
        eligible+=1
        for w in real_parts(q):
            if sum(t[0] in 'BCYDXLUSHZT' for t in w)<2*len(uniq):continue
            if (uniq,w) not in memo:memo[uniq,w]=list(paths(n,w,uniq,missing))
            ok=memo[uniq,w]
            if not ok:continue
            assert (uniq,w) not in survived
            survived.add((uniq,w))
            D=sum(t[0]=='D' for t in q.elements())
            assert D==(1 if missing else 2)
            assert sum(t[0]=='L' for t in w)==D
            # Every L is now a simple zero of I/Psi, whose degree is D.
            for hist in ok:
                histories+=1
                neg={'S'+i for i in uniq}
                if missing:neg.update(tri)
                reduced=[t if t[0] in 'DL' else '-' for t,*_ in hist if t in neg or t[0] in 'DL']
                word=''.join(t[0] for t in reduced)
                assert '-L-' in word*2, (p,word)
    return total,eligible,len(memo),len(survived),histories

if __name__=='__main__':
    profiles=['011121332221322','011122332221222','011122332221312','111111222222233','111112222222223']
    for p in profiles:
        print(p,*search(p,12))
