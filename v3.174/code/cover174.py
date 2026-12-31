"""Alternative verification of the collision tests. Integer vector arithmetic."""
import limit
from itertools import combinations, combinations_with_replacement
from collections import Counter
from pathlib import Path
import csv

root=Path(__file__).resolve().parents[1]/'results'
edges=[''.join(ij) for ij in combinations('12345',2)]
def read(f):
    return list(csv.DictReader((root/f).read_text().splitlines(),delimiter='\t'))
def atoms(e):
    # Generate parts as unlabelled multisets of available edge copies.
    for k in (1,2,3):
        for c in combinations_with_replacement(sorted(e),k):
            if Counter(c)-e:
                continue
            size=len(set(''.join(c)))
            if k==1:
                yield 'D',c
                yield 'Y',c
            elif k==2 and size==2:
                yield 'X',c
            elif k==2 and size==4:
                yield 'L',c
            elif k==3 and len(set(c))==3 and size==3:
                yield 'T',c
            elif k==3 and size==4 and len(set(c))==2:
                yield 'M',c

def validate(parts,target,w,n):
    degree=Counter()
    cost=Counter()
    types=Counter()
    for k,c in parts:
        degree.update(c)
        if k in 'DXY':
            cost[c[0]]+=2 if k=='Y' else 1
        types[k]+=1
    return (degree==target and not cost-w and types['D']>0
            and types['D']>=max(types[k] for k in 'XYLM')
            and types['Y']<=n//3-4+sum(types[k] for k in 'TLM'))

def multisets(options,remaining,used,start=0):
    if not remaining:
        yield used
        return
    for j in range(start,len(options)):
        k,c=options[j]
        sub=Counter(c)
        if not sub-remaining:
            yield from multisets(options,remaining-sub,used+[(k,c)],j)

data=read('collisions174.tsv')
prev=read('profiles174.tsv')
assert [(r['n'],r['profile']) for r in data]==[(r['n'],r['profile']) for r in prev
                                                    if r['stage']=='pass' and r['g']=='6']
counts=Counter()
small=[]
for r in data:
    p=r['profile']
    n=int(r['n'])
    w=Counter(dict(zip(list('12345')+edges,map(int,p),strict=True)))
    A=sum(w[i] for i in '12345')
    e=Counter({q:n-sum(v for i,v in w.items() if all(k in i for k in q) or
                       all(k not in i for k in q)) for q in edges})
    assert min(e.values())>=0
    e=+e
    k=r['status']
    counts[n,k]+=1
    if A<5:
        assert k=='outside' and r['witness']=='-'
        continue
    options=list(atoms(e))
    if k=='pass':
        parts=[(s[0],tuple(sorted(s[2:].split(',')))) for s in r['witness'].split()]
        assert all(x in options for x in parts)
        assert validate(parts,e,w,n)
        if n==12 and sum(e.values())==2:
            small.append((p,parts))
    else:
        assert k=='fail' and r['witness']=='-'
        assert not any(validate(m,e,w,n) for m in multisets(options,e,[]))
assert small==[('012224333112011',[('D',('15',)),('D',('15',))])]
assert counts=={(12,'outside'):191,(12,'pass'):46,(12,'fail'):5,
                (15,'outside'):213,(15,'pass'):153,(15,'fail'):7}
print('404 outside, 199 witnesses, 12 exclusions by independent multiset enumeration.')
print('Unique degree 12 candidate for E=2: 012224333112011, pair 15 twice.')
