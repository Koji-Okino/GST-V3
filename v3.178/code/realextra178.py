"""Degree 15, gap six, E=4. The three remaining profiles.
Allocation and real order routines adapted from v3.176.
"""
from pathlib import Path
from runpy import run_path
run_path(str(Path(__file__).resolve().with_name("limit.py")))
from collections import Counter
from fractions import Fraction as F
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


@lru_cache(None)
def step(o,u,psi,t,K):
    c,s = t[0],t[1:]
    if c in 'LU':
        v = advance(o,u,t)
        if v:return *v,(psi if c=='L' else -psi)
        return
    if c=='Z':return o,-u,psi
    v = -psi if c in 'SRHBXY' else psi
    if c in 'SRWH':
        if s not in (o[0],o[-1]):return
        if s in K and (u!=1 or psi!=(-1 if o[0]==s else 1)):return
        if c=='W':return o,u,v
        nxt = s+o[:0:-1] if s==o[0] else o[-2::-1]+s
        return nxt, (u if c=='R' else -u), v
    if u!=-1:return
    left = set(s)==set(o[:2])
    if not left and set(s)!=set(o[-2:]):return
    row = o if left else o[::-1]
    a,b = row[:2],row[2:]
    if c in 'BXY':a = a[::-1]
    if c in 'BDX':b = b[::-1]
    return (a+b if left else (a+b)[::-1]),1,v

def walks(w,K):
    # Fix the unique mark on label 1 first, with label 1 smallest.
    j = w.index('S1')
    other = w[:j]+w[j+1:]
    def visit(o,u,psi,pending,goal,path):
        if not pending:
            if (o,u,psi)==(goal,1,1):yield path
            return
        for j,t in enumerate(pending):
            if j and pending[j-1]==t:continue
            nxt = step(o,u,psi,t,K)
            if nxt:
                yield from visit(*nxt,pending[:j]+pending[j+1:],goal,path+[(t,o,u,psi)])
    for perm in permutations('2345'):
        o = '1'+''.join(perm)
        yield from visit(*step(o,1,-1,'S1',K),other,o[::-1],[('S1',o,1,-1)])

profiles = ('111222422422332','111223322423322','111224422422330')
K = '123'
levels = (-F(17,250), -F(3,50), -F(1,100))

def variation(p,h,y):
    # Each K label gains excess equal to the number of incident residual
    # copies. At L or U the unpaired label gets a negative residue.
    w = dict(zip(T,map(int,p),strict=True))
    e = {s:15-sum(w[t] for t in T if len(set(s)&set(t))!=1) for s in P}
    poles = {i:-16-sum(e[s] for s in P if i in s) for i in K}
    for t,o,u,psi in h:
        if t[0] in 'LU':
            assert set(V)-set(t[1:])=={'1'}
            poles['1']+=F(1,2) if t[0]=='L' else F(2,3)
    tape = []
    sign = 1
    for t,o,u,psi in h:
        if t[0]=='D':
            eps = -1 if set(t[1:])==set(o[:2]) else 1
            tape.append(sign*psi*eps)
            sign = -sign
        elif t[0]=='S' and t[1] in K:
            x=poles[t[1]]
            v=F(-(x-2)*(2*x-1),27*(2*x*x+15*x+42))
            assert v!=y
            tape.append(sign*(1 if v>y else -1))
        elif t[0]=='S' and u==1:
            eps = -1 if t[1]==o[0] else 1
            if psi==eps and y>-F(1,87):tape.append(-sign)
            if psi==-eps and y<-F(1,87):tape.append(sign)
        elif t[0]=='X':tape.append(-sign)
        elif t[0]=='L':tape.append(sign)
    return sum(a!=b for a,b in zip(tape,tape[1:]+[sign*tape[0]]))

def check(p):
    words = {}
    total = 0
    for q in allocations(15,p):
        total+=1
        if any(q['R'+i] for i in K):continue
        for w in real_parts(q):
            if sum(t[0] in 'BCYDXLUSHZ' for t in w)<2*len(K):continue
            assert w not in words
            words[w]=q
    counts = Counter()
    for w,q in words.items():
        d = sum(n for t,n in q.items() if t[0]=='D')
        r = sum(t[0]=='D' for t in w)
        extra = any(t[0] in 'LU' for t in q)
        # Test every exception to the stated necessary conditions.
        allowed = not extra and ((d,r) in (
            {(2,0),(4,0),(4,2)}, {(4,0)}, {(4,0),(4,2)})[profiles.index(p)])
        if allowed:continue
        counts['words']+=1
        for h in walks(w,K):
            counts['walks']+=1
            for j,y in enumerate(levels):
                if variation(p,h,y)>d:
                    counts[j]+=1
                    break
            else:
                assert sum(t[0]=='S' for t in w)==7
                assert all(u==1 for t,o,u,psi in h if t[0] in 'SZ')
                assert not extra
                m=Counter(t[0] for t in q.elements())
                assert not (m['C']+m['R'])
                dx = (d,m['X'],m['Y'],m['Z'])
                assert dx in ([(2,1,0,1),(3,0,1,0)] if p==profiles[0] else [(4,0,0,1)])
                assert m['Z']==w.count('Z')
                assert 7-F(5,6)*d-F(7,4)*m['X']-F(4,5)*m['Y']>0
                counts['Y']+=m['Y']
                counts['reciprocal']+=1
    assert counts['Y']==(72 if p==profiles[0] else 0)
    return total,len(words),*(counts[i] for i in ('words','walks',0,1,2,'reciprocal'))

if __name__=='__main__':
    print('profile allocations real testedReal walks level1 level2 level3 reciprocal')
    expected = [(178,4732,859,1440,1248,96,0,96),
                (705,343,146,658,624,4,28,2),
                (182,2252,571,0,0,0,0,0)]
    for p,target in zip(profiles,expected,strict=True):
        out=check(p)
        print(p,*out)
        assert out==target
