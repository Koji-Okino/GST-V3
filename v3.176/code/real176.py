"""Necessary order and sign conditions on triangle-free residual graphs."""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from collections import Counter
from csv import DictReader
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
    assert min(e.values()) >= 0 and sum(e.values()) in (4,6,8)
    edges = [s for s in P if e[s]]
    assert not any(len(set(a+b+c)) == 3 for a,b,c in combinations(edges,3))
    packets = {}
    for s in edges:
        for t, k in [('D',1),('X',2),('Y',1)]:
            packets[t+s] = Counter([s]*k)
    for a,b in combinations(edges,2):
        if set(a).isdisjoint(b):
            packets['L'+a+b] = Counter([a,b])
            for i,j in ((a,b),(b,a)):
                packets['U'+i+j] = Counter([i,i,j])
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
        if D < max(1,counts['X'],counts['Y'],counts['L'],counts['U']):
            continue
        for t in base.elements():
            if t[0] in 'DXY':
                rem[t[1:]] -= 2 if t[0]=='Y' else 1
        if min(rem.values()) < 0:
            continue
        budget = n//3 - 4 + counts['L'] + counts['U'] - counts['Y']
        for q in ordinary(T, rem, budget, base):
            c = Counter(t[0] for t in q.elements())
            if max(c['C'], c['W']+2*c['H']+c['U']) <= D:
                # The upper bound in [2, (21)] follows on each edge.
                assert all(q['D'+ij] <= min(w[ij],e[ij]) for ij in P)
                yield q

def real_parts(q):
    # Conjugates have identical labels and type. Positive simple poles
    # require at least one intervening sign change.
    pos = sorted(t for t in q if t[0] in 'BCYDXLU')
    other = sorted(t for t in q if t not in pos)
    required = sum(q[t]%2 for t in pos)
    for counts in product(*(range(q[t]%2,q[t]+1,2) for t in other)):
        potential = sum(c for c,t in zip(counts,other) if t[0] in 'SHZ')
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


def walk(word,n,unique,*,check_endpoint=True):
    # Start at a unique singleton. Reverse all five forms if necessary
    # so that the isolated value is the least. Before the crossing,
    # u is positive and the cubic differential is negative.
    anchor = 'S'+unique[0]
    pending = Counter(word)
    pending[anchor] -= 1
    def visit(order, sign, psi, target, left):
        if not left:
            if not check_endpoint:
                return True
            return order==target and sign==1 and psi==(-1)**(n+1)
        for t in pending:
            if not pending[t]:
                continue
            if t[0]=='S' and t[1] in unique:
                if sign!=1 or psi!=(-1 if order[0]==t[1] else 1):
                    continue
            v = advance(order,sign,t)
            if v:
                pending[t] -= 1
                after = -psi if t[0] in 'SRHBXYU' else psi
                if visit(*v,after,target,left-1):
                    return True
                pending[t] += 1
        return False
    for p in permutations(V.replace(unique[0],'')):
        order = unique[0]+''.join(p)
        first = advance(order,1,anchor)
        if visit(*first,1,order[::-1] if n%2 else order,len(word)-1):
            return True
    return False

if __name__=='__main__':
    data = Path(__file__).resolve().parents[1]/'data'
    tests = {
        '111111223223222','111122221232321','111122222222222',
        '111111134134344','111111224224344','111112233323433',
        '111122242242423','111122333333322','111123332332323',
        '111133332332322','111223322333331','111223422422331'
    }
    def read(name):
        with (data/name).open(encoding='ascii') as stream:
            return list(DictReader(stream,delimiter='\t'))
    rows = read('gap175.tsv')
    four = read('four175.tsv')
    assert four == [r for r in rows if r['status']=='retained' and r['E']=='4']
    assert len(four)==11
    relaxed = 0
    for row in rows:
        p,n = row['profile'],int(row['n'])
        if p not in tests:
            continue
        tests.remove(p)
        assert row['status']=='retained'
        unique = ''.join(i for i,a in zip(V,p) if a=='1')
        assert unique
        real = set()
        count = 0
        for q in allocations(n,p):
            count += 1
            if any(q['R'+i] for i in unique):
                continue
            for v in real_parts(q):
                # The prescribed negative poles also need an intervening
                # sign change. Other odd singleton poles can have either sign.
                if sum(t[0] in 'BCYDXLUSHZ' for t in v) >= 2*len(unique):
                    real.add(v)
        admitted = [v for v in sorted(real) if walk(v,n,unique)]
        print(n,p,count,len(real),len(admitted))
        assert not admitted
        # Secondary test. Keep the sign and order rules at each event,
        # omit (11) at the end, and try every eligible starting label.
        for first in unique:
            anchors = first + unique.replace(first,'')
            for v in sorted(real):
                assert not walk(v,n,anchors,check_endpoint=False)
                relaxed += 1
    assert not tests and relaxed == 2275
