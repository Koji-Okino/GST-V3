"""Reverse traversal of the real words in (8), with a second enumeration of allocations."""
from pathlib import Path
from runpy import run_path
from functools import cache
from itertools import permutations, combinations, product
from collections import Counter
code = Path(__file__).resolve().parent
run_path(str(code/'limit.py'))
# Load the forward implementation only to compare the two outputs.
forward = run_path(str(code/'real177.py'))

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
    # Since D >= 1, at most one T or F can occur.
    missing = {i for i in labels if w[i]==0}
    options=[] if missing else [('',None)]
    for tri in combinations(labels,3):
        inside=[''.join(t) for t in combinations(tri,2)]
        if not all(e[s] for s in inside): continue
        if not missing.intersection(tri):
            options.append(('T'+''.join(tri),inside))
        if not missing:
            for i in labels:
                if i not in tri and w[i]:
                    options.append(('F'+i+''.join(tri),inside))
    for extra,inside in options:
        reduced=e.copy()
        if inside:
            for s in inside:
                reduced[s]-=1
        isolated=extra[1] if extra.startswith('F') else None
        singles=[]
        for blocks in product(*([[]] if i==isolated else single(i) for i in labels)):
            ev=sum(blocks,[])
            c=Counter(x[0] for x in ev)
            singles.append((ev,c['R'],c['W']+2*c['H']))
        for left,un in unmarked(reduced,[],0):
            budget=n//3-4+len(un)+int(bool(extra))
            for blocks in product(*(pairs(s,left[s],budget) for s in edges)):
                ev=un+sum(blocks,[])+([extra] if extra else [])
                c=Counter(x[0] for x in ev)
                free=budget-c['C']-c['Y']
                if free<0 or c['D']<max(1,c['X'],c['Y'],c['L'],c['C']):
                    continue
                for marks,nr,high in singles:
                    if nr<=free and high+c['U']+c['F']<=c['D']:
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
            yield from choose(k+1,word+[v]*i,u,kappa+i*(v[0] in 'SHZT'))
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
    if c=='T':
        for k in ([1] if u<0 else [0,2]):
            if set(o[k:k+3])==set(a[1:]):
                return o[:k]+o[k:k+3][::-1]+o[k+3:],-u,-psi
        return
    if c=='F':
        if a[1] not in (o[0],o[-1]):return
        y=o if o[0]==a[1] else o[::-1]
        if set(y[1:4])==set(a[2:]):
            prev=y[:1]+y[-1]+y[1:4]
        elif set(y[2:])==set(a[2:]):
            prev=y[:1]+y[2:]+y[1]
        else:return
        return (prev if y==o else prev[::-1]),u,psi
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

def reverse_histories(word,K,missing):
    anchor='S'+K[0]
    rest=list(word)
    rest.remove(anchor)
    def rec(o,u,p,seq,goal,acc):
        if not seq:
            if (o,u,p)==goal:
                yield tuple(reversed(acc))
            return
        for idx,a in enumerate(seq):
            if idx and seq[idx-1]==a:continue
            if a[0]=='T' and missing and u>0:continue
            step=backwards(o,u,p,a,K)
            if step:
                yield from rec(*step,seq[:idx]+seq[idx+1:],goal,acc+[(a,*step)])
    for perm in permutations('12345'.replace(anchor[1],'')):
        init=(anchor[1]+''.join(perm),1,-1)
        goal=(anchor[1]+''.join(reversed(perm)),-1,1)
        assert backwards(*goal,anchor,K)==init
        # The last step in the reversed scan undoes the first singleton.
        if goal:
            for h in rec(*init,rest,goal,[]):
                yield ((anchor,*init),)+h

def known(profile,packet):
    labels={i for i,t in zip('12345',profile) if t=='1'}
    for symbol in packet:
        if symbol[0]=='F':
            labels.discard(symbol[1])
        if symbol[0]=='T' and '0' not in profile[:5]:
            labels.intersection_update(symbol[1:])
    return ''.join(sorted(labels))

def check(p):
    allocations=set()
    accepted=0
    multisets=set()
    for ev in enumerate_by_edge(12,p):
        key=tuple(sorted(ev.items()))
        assert key not in allocations
        allocations.add(key)
        K=known(p,ev)
        if all(ev['S'+i]==1 for i in K):accepted+=1
        multisets.update((K,w) for w in words(ev,K))
    a=len(allocations)
    other=set()
    for ev in forward['allocations'](12,p):
        allocations.remove(tuple(sorted(ev.items())))
        K=known(p,ev)
        if all(ev['S'+i]==1 for i in K):
            for w in forward['real_parts'](ev):
                if sum(t[0] in 'BCYDXLUSHZT' for t in w)>=2*len(K):
                    other.add((K,w))
    assert not allocations and multisets==other
    admitting=total=0
    sixth=Counter()
    for K,w in sorted(multisets):
        missing='1' if p[0]=='0' else ''
        histories=set(reverse_histories(w,K,missing))
        assert histories=={tuple(h) for h in forward['paths'](12,w,K,missing)}
        if p=='111110222222333':
            for h in histories:
                # Repeat the local proof directly on the incoming states
                # obtained by reversing every transition.
                if any((psi==u)!=(o[-1]==t[1]) for t,o,u,psi in h if t[0]=='F'):
                    continue
                sixth['start']+=1
                assert any(t=='T345' for t,*_ in h)
                event={t:(o,u,psi) for t,o,u,psi in h}
                if 'S2' not in event:
                    continue
                o,u,psi=event['S2']
                if u<0 or o[-1 if psi>0 else 0]!='2':
                    continue
                sixth['label2']+=1
                o,u,psi=event['S1']
                assert u<0 and o[-1 if psi>0 else 0]=='1'
        admitting+=int(bool(histories))
        total+=len(histories)
    if p=='111110222222333':
        assert sixth=={'start':720,'label2':12}
    return a,accepted,len(multisets),admitting,total

stats=[]
for name in ['real177','fiber177']:
    for line in (code.parent/'results'/(name+'.log')).read_text().splitlines():
        if not line[0].isdigit(): continue
        p,*values=line.split()
        counts=check(p)
        assert counts==tuple(map(int,values[:5]))
        stats.append(counts)
        print(p,*counts)
assert len(stats)==6
print('Matching allocations, eligible allocations, real multisets, admitting and walks:',
      *(sum(v) for v in zip(*stats)))
