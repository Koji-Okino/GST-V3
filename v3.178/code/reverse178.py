"""Recompute allocations and compare complete lists of marked walks in reverse."""
from pathlib import Path
from runpy import run_path
from functools import cache
from itertools import permutations, combinations, product
from collections import Counter
code = Path(__file__).resolve().parent
run_path(str(code/'limit.py'))
# Load the forward implementation only to compare the two outputs.

def enumerate_by_edge(n, profile):
    # Compute residual degrees from the degrees incident to each vertex.
    labels = '12345'
    edges = [''.join(x) for x in combinations(labels,2)]
    w = dict(zip(list(labels)+edges,map(int,profile),strict=True))
    inc = {i:sum(w[s] for s in edges if i in s) for i in labels}
    d = sum(w.values())
    e = {s:n-d+sum(w[i]+inc[i] for i in s)-2*w[s] for s in edges}
    assert min(e.values())>=0 and 7*n-3*d==6
    # First choose the unmarked 221 points, with the doubled edge first in U.
    types = []
    for s,t in combinations(edges,2):
        if e[s] and e[t] and set(s).isdisjoint(t):
            types += [('L'+s+t,s,t,1),('U'+s+t,s,t,2),('U'+t+s,t,s,2)]

    def unmarked(left,ev,index):
        if index == len(types):
            yield left,ev
            return
        name,s,t,k = types[index]
        for num in range(1+min(left[s]//k,left[t])):
            rem = left.copy()
            rem[s] -= num*k
            rem[t] -= num
            yield from unmarked(rem,ev+[name]*num,index+1)

    # For each pair solve B+2C+D+X+2Y=w and D+2X+Y=left.
    def pairs(s,left,budget):
        for x in range(left//2+1):
            for y in range(min(budget,left-2*x)+1):
                nd = left-2*x-y
                ordinary = w[s]-nd-x-2*y
                for c in range(min(budget-y,ordinary//2)+1):
                    b = ordinary-2*c
                    yield ['B'+s]*b+['C'+s]*c+['D'+s]*nd+['X'+s]*x+['Y'+s]*y

    # For each singleton solve S+R+2W+3H=w. Each entry here is a mark.
    def single(i):
        for h in range(w[i]//3+1):
            for m in range((w[i]-3*h)//2+1):
                simple = w[i]-2*m-3*h
                for r in range(simple+1):
                    yield ['H'+i]*h+['W'+i]*m+['S'+i]*(simple-r)+['R'+i]*r
    singles = []
    for blocks in product(*(single(i) for i in labels)):
        ev = sum(blocks,[])
        c = Counter(x[0] for x in ev)
        singles.append((ev,c['R'],c['W']+2*c['H']))

    for left,un in unmarked(e,[],0):
        budget = n//3-4+len(un)
        for blocks in product(*(pairs(s,left[s],budget) for s in edges)):
            ev = un+sum(blocks,[])
            c = Counter(x[0] for x in ev)
            free = budget-c['C']-c['Y']
            if free<0 or c['D']<max(1,c['X'],c['Y'],c['L'],c['C']):
                continue
            for marks,nr,high in singles:
                if nr <= free and high+c['U']<=c['D']:
                    yield Counter(ev+marks+['Z']*(free-nr))

permitted={
    'B':(1,1),'C':(2,2),'D':(2,1),'X':(3,1),'Y':(3,2),
    'L':(1,1),'U':(2,1)
}
# First remove conjugate pairs, imposing the count of sign changes directly.
def words(events, singles):
    counts=Counter(events)
    if any(counts['S'+v]!=1 for v in singles):
        return
    kinds=sorted(counts, key=lambda s:(s[0] in permitted,s))
    def choose(k,word,j,kappa):
        if k==len(kinds):
            if 2*len(singles)<=j+kappa and j<=kappa:
                yield tuple(sorted(word))
            return
        v=kinds[k]
        for i in range(counts[v]%2,counts[v]+1,2):
            u=j+i*(v[0] in permitted)
            if v[0] in permitted and u>kappa:
                break
            yield from choose(k+1,word+[v]*i,u,kappa+i*(v[0] in 'SHZ'))
    yield from choose(0,[],0,0)

@cache
def backwards(o,u,psi,a,unique):
    # o and both signs are the data immediately AFTER the event.
    c=a[0]
    if c=='Z':
        return o,-u,psi
    def flip(block,degree):
        return block[::-1] if degree%2 else block
    if c in permitted:
        if u!=1:
            return
        k,l=permitted[c]
        outer = c in 'LU'
        if set(o[:2])==set(a[1:3]):
            left=True
        elif set(o[3:])==set(a[1:3]):
            left=False
        else:
            return
        seq=o if left else o[::-1]
        if outer:
            if set(seq[3:])!=set(a[3:]):
                return
            earlier=flip(seq[:2],k)+seq[2]+flip(seq[3:],l)
            pole=k+l
        else:
            earlier=flip(seq[:2],k)+flip(seq[2:],l)
            pole=k+3*l-3*min(k,l)
        return (earlier if left else earlier[::-1]), -1, (-1)**pole*psi
    assert c in 'SRWH'
    m='SWH'.index(c)+1 if c!='R' else 1
    if a[1]==o[0]:
        eps=-1
        earlier=o[0]+flip(o[1:],m)
    elif a[1]==o[-1]:
        eps=1
        earlier=flip(o[:-1],m)+o[-1]
    else:
        return
    if a[1] in unique and (psi!=-eps or u!=-1):
        return
    return earlier, u if c=='R' else u*(-1)**m, psi*(-1)**(3*m)

main=run_path(str(code/'real178.py'))
extra=run_path(str(code/'realextra178.py'))
from fractions import Fraction as F
def reverse_walks(word,K):
    last=word.index('S1')
    rest=word[:last]+word[last+1:]
    def rec(after,rem,goal,suffix):
        if not rem:
            if backwards(*after,'S1',K)==goal:
                yield (('S1',*goal),)+suffix
            return
        for j,t in enumerate(rem):
            if j and rem[j-1]==t:
                continue
            prev=backwards(*after,t,K)
            if prev:
                yield from rec(prev,rem[:j]+rem[j+1:],goal,((t,*prev),)+suffix)
    for seq in permutations('2345'):
        o=''.join(seq)+'1'
        yield from rec((o,1,1),rest,(o[::-1],1,-1),())

def crossings(p,path,K,level):
    # Local samples give left and right signs. Count changes between them,
    # avoiding any use of the sign of a globally chosen linear factor.
    edges=[''.join(x) for x in combinations('12345',2)]
    w=dict(zip(list('12345')+edges,map(int,p),strict=True))
    def edge(x):
        return 15-sum(v for s,v in w.items() if len(set(x)&set(s))!=1)
    adjust=sum((F(1,2) if t[0]=='L' else F(2,3))
               for t,*_ in path if t[0] in 'LU')
    signs=[]
    for t,o,u,psi in path:
        c=t[0]
        if c=='D':
            v=psi if o[-1] in t else -psi
            signs.append((v,-v))
            continue
        if c=='S' and t[1] in K:
            z=-16-sum(edge(x) for x in edges if t[1] in x)
            if t[1]=='1':
                z+=adjust
            val=-(z-2)*(2*z-1)-level*27*(2*z*z+15*z+42)
        elif len(K)==4:
            continue
        elif c=='S' and u>0:
            lhs=psi*(1 if o[-1]==t[1] else -1)
            val=-F(1,87)-level
            if lhs*val>=0:
                continue
        elif c=='L':
            val=-level
        elif c=='X':
            val=-F(7,81)-level
        else:
            continue
        assert val
        s=1 if val>0 else -1
        signs.append((s,s))
    return sum(a[1]!=b[0] for a,b in zip(signs,signs[1:]+signs[:1]))

def audit(p,idx):
    K=''.join(i for i,k in zip('12345',p) if k=='1')
    m=main if idx<2 else extra
    table={}
    ref={}
    forward=list(m['allocations'](p) if idx<2 else m['allocations'](15,p))
    other=list(enumerate_by_edge(15,p))
    key=lambda q:tuple(sorted(q.elements()))
    assert sorted(map(key,forward))==sorted(map(key,other))
    for q in forward:
        if idx<2:
            candidates=main['real_words'](q,K)
        elif any(q['R'+i] for i in K):
            continue
        else:
            candidates=(w for w in extra['real_parts'](q)
                if sum(t[0] not in 'RW' for t in w)>=2*len(K))
        for w in candidates:
            assert w not in ref
            ref[w]=key(q)
    for q in other:
        for w in words(q,K):
            assert w not in table
            table[w]=key(q)
    assert table==ref
    walked=checked=sampled=0
    for w,tokens in table.items():
        if idx>=2:
            poles=sum(t[0]=='D' for t in tokens)
            real=sum(t[0]=='D' for t in w)
            if not any(t[0] in 'LU' for t in tokens) and (
                    (poles,real)==(4,0) or
                    (poles,real)==(4,2) and idx!=3 or
                    (poles,real)==(2,0) and idx==2):
                continue
        checked+=1
        paths=sorted(reverse_walks(w,K))
        assert paths==sorted(tuple(h) for h in m['walks'](w,K))
        walked+=len(paths)
        for h in paths:
            if idx==0:
                assert crossings(p,h,K,-F(17,250))==main['variation'](h)
                sampled+=1
            if idx>=2:
                for y in extra['levels']:
                    assert crossings(p,h,K,y)==extra['variation'](p,h,y)
                    sampled+=1
    return len(other),len(table),checked,walked,sampled
print('profile allocations multisets tested walks variationCounts')
for idx,p in enumerate(main['profiles']+extra['profiles']):
    print(p,*audit(p,idx))
