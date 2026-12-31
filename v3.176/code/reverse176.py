"""Reverse traversal of the real words in (12), with a second enumeration of allocations."""
from pathlib import Path
from runpy import run_path
from functools import cache
from itertools import permutations, combinations, product
from collections import Counter
code = Path(__file__).resolve().parent
run_path(str(code/'limit.py'))
# Load the forward implementation only to compare the two outputs.
forward = run_path(str(code/'real176.py'))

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

def possible(n,word,unique):
    # Choose the LAST degree-one label as anchor. After crossing it in
    # the backwards direction the isolated entry is the largest.
    anchor=unique[-1]
    initial='S'+anchor
    others=word[:word.index(initial)]+word[word.index(initial)+1:]
    @cache
    def search(o,u,psi,rest,start):
        if not rest:
            return (o,u,psi)==start
        for i,t in enumerate(rest):
            if i and rest[i-1]==t:
                continue
            step=backwards(o,u,psi,t,unique)
            if step and search(*step,rest[:i]+rest[i+1:],start):
                return True
        return False
    for seq in permutations('12345'.replace(anchor,'')):
        o=''.join(seq)+anchor
        end=(o[::-1] if n%2 else o,-1,(-1)**(n+1))
        if search(*backwards(o,-1,-1,initial,unique),others,end):
            return True
    search.cache_clear()
    return False

checked = allocated = 0
for line in (code.parent/'results/real176.log').read_text().splitlines():
    deg,p,a,b,c=line.split()
    labels=''.join(i for i,x in zip('12345',p) if x=='1')
    # Check equality of labelled multisets, including all multiplicities.
    rows = set()
    found = set()
    for events in enumerate_by_edge(int(deg),p):
        key = tuple(sorted(events.items()))
        assert key not in rows
        rows.add(key)
        found.update(words(events,labels))
    assert len(rows)==int(a) and len(found)==int(b)
    assert c=='0' and not any(possible(int(deg),x,labels) for x in sorted(found))
    checked += len(found)
    allocated += len(rows)
    expected = set()
    for events in forward['allocations'](int(deg),p):
        rows.remove(tuple(sorted(events.items())))
        if not any(events['R'+i] for i in labels):
            for word in forward['real_parts'](events):
                if sum(t[0] in 'BCYDXLUSHZ' for t in word)>=2*len(labels):
                    expected.add(word)
    assert not rows and found==expected
assert (allocated,checked)==(32745,471)
print('Two enumerations agree on',allocated,'labelled allocations and',checked,'real multisets.')
print('Reverse traversal admitted 0.')
