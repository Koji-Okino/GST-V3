"""Degree 15, gap six and residual degree four. The first and fourth rows."""
from collections import Counter
from functools import cache
from itertools import combinations, permutations, product
from fractions import Fraction
from pathlib import Path
from runpy import run_path

run_path(str(Path(__file__).resolve().with_name("limit.py")))

labels = '12345'
pairs = [''.join(x) for x in combinations(labels,2)]
profiles = ('111132332332422', '111223412423331')

def allocations(p):
    """Use geometric counts. These residual graphs have no disjoint edges."""
    w = dict(zip(list(labels)+pairs, map(int,p), strict=True))
    e = {s:15-sum(w[t] for t in w if len(set(s)&set(t)) != 1) for s in pairs}
    residual = [s for s in pairs if e[s]]
    assert residual == (['35','45'] if p==profiles[0] else ['23','35'])
    assert all(e[s]==2 for s in residual)
    # Pair equations B+2C+D+X+2Y=w and D+2X+Y=e, with C+Y<=1.
    def pair(s):
        for c,y in ((0,0),(1,0),(0,1)):
            for x in range(e[s]//2+1):
                d = e[s]-2*x-y
                b = w[s]-2*c-d-x-2*y
                if min(b,d)>=0:
                    yield [t+s for t in 'B'*b+'C'*c+'D'*d+'X'*x+'Y'*y]
    def single(i):
        for r in range(2):
            for t in {0:[''],1:['S'],2:['SS','W'],3:['SSS','SW','H']}[w[i]-r]:
                yield [c+i for c in t+'R'*r]
    singles = [sum(a,[]) for a in product(*(single(i) for i in labels))]
    for terms in product(*(pair(s) for s in pairs)):
        marks = sum(terms,[])
        m = Counter(t[0] for t in marks)
        if m['C']+m['Y']>1 or m['D']<max(1,m['X'],m['Y'],m['C']):
            continue
        for a in singles:
            counts = m + Counter(t[0] for t in a)
            z = 1-counts['R']-counts['C']-counts['Y']
            if z>=0 and counts['W']+2*counts['H']<=counts['D']:
                yield Counter(marks+a+['Z']*z)

def real_words(q,K):
    """Remove conjugate pairs. Each positive pole needs an intervening flip."""
    if any(q['S'+i]!=1 for i in K):return
    first = sorted(t for t in q if t[0] in 'SRWHZ')
    last = sorted(t for t in q if t not in first)
    def add_pairs(words, slack, j):
        if j==len(last):
            yield tuple(sorted(words))
            return
        t = last[j]
        for extra in range(0,min(q[t],slack)+1,2):
            yield from add_pairs(words+[t]*(q[t]%2+extra),slack-extra,j+1)
    required = sum(q[t]%2 for t in last)
    for nums in product(*(range(q[t]%2,q[t]+1,2) for t in first)):
        words = [t for t,n in zip(first,nums) for _ in range(n)]
        k = sum(t[0] in 'SHZ' for t in words)
        if k >= required:
            for w in add_pairs(words,k-required,0):
                if sum(t[0] not in 'RW' for t in w)>=2*len(K):
                    yield w

@cache
def step(o,u,psi,t,K):
    c,s = t[0],t[1:]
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

def variation(path):
    # Multiply r-lambda by the product of all real pole factors. A factor
    # reverses sign on crossing its root. Keep the incoming sign at a pole.
    tape = []
    sign = 1
    for t,o,u,psi in path:
        if t in ('S1','S2'):tape.append(-sign)
        if t in ('S3','S4'):tape.append(sign)
        if t[0]=='D':
            eps = -1 if set(t[1:])==set(o[:2]) else 1
            tape.append(sign*psi*eps)
            sign = -sign
    return sum(a!=b for a,b in zip(tape,tape[1:]+[sign*tape[0]]))

def check(p):
    K = ''.join(i for i,a in zip(labels,p) if a=='1')
    words = {}
    total = 0
    for q in allocations(p):
        total += 1
        for w in real_words(q,K):
            assert w not in words
            words[w] = q
    admissible = n = rejected = 0
    cases = Counter()
    histogram = Counter()
    for w,q in words.items():
        d = sum(n for t,n in q.items() if t[0]=='D')
        seen = False
        for path in walks(w,K):
            seen = True
            n += 1
            if p==profiles[0]:
                v = variation(path)
                histogram[d,v] += 1
                if v>d:
                    rejected += 1
                    continue
            # All seven simple poles are real, with negative residues.
            assert sum(t[0]=='S' for t in w)==7
            assert all(u==1 for t,o,u,psi in path if t[0] in 'SZ')
            m = Counter(t[0] for t in q.elements())
            key = (m['D'],m['Y'],m['Z'])
            assert key in ((4,0,1),(3,1,0))
            assert m['X']==m['C']==m['R']==0
            assert w.count('Z')==m['Z']
            assert 7-Fraction(5,6)*m['D']-Fraction(4,5)*m['Y']>0
            cases[key]+=1
        admissible += int(seen)
    if p==profiles[0]:
        assert histogram=={(4,6):400,(4,4):16}
    return total,len(words),admissible,n,rejected,cases[4,0,1],cases[3,1,0]

def s(p):
    return Fraction(-(p-2)*(2*p-1),27*(2*p*p+15*p+42))

if __name__=='__main__':
    assert s(-16)<Fraction(-17,250)<s(-18)
    print('profile allocations real admitting walks variation D4Z D3Y')
    for p,expected in zip(profiles,[(123,252,26,416,400,16,0),(162,49,2,278,0,224,54)]):
        values = check(p)
        print(p,*values)
        assert values==expected
