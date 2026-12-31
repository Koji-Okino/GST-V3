"""Refining the last profile by signs and the real degrees of two quintics."""
from runpy import run_path
from pathlib import Path
from itertools import permutations
from collections import Counter
g=run_path(str(Path(__file__).with_name('ord180.py')),run_name='imported')
multisets,change=g['multisets'],g['change']
def eligible(path):
    # A zero with increasing u, a regular singleton or a positive S is needed.
    if not any(t[0]=='R' or (t[0] in 'SZ' and u==-1) for t,o,u,v in path): return False
    for i in '45':
        strong=False
        present=False
        for t,o,u,v in path:
            if t[1:]!=i:continue
            eps=-1 if i==o[0] else 1
            if t[0]=='R' and v==eps:return False
            if t[0] in 'SR':present=True
            if t[0]=='S' and u==1 and v==eps:strong=True
        if present and not strong:return False
    return True

def winding(path):
    for i,j in [('1','2'),('2','1')]:
        sign=1
        n=d=0
        for t,o,u,v in path:
            if t[1:] in ('34',i+'5'): n+=sign
            if t[1:] in ('35',i+'4'): d+=sign
            if t=='S'+j or t[0] in 'RZ':sign*=-1
        if abs(n)!=1 or abs(d)!=1:return False
    return True

def walks(events):
    def visit(o,u,v,pending,goal,path):
        if not pending:
            if (o,u,v)==(goal,1,1):yield path
            return
        for j,t in enumerate(pending):
            if j and t==pending[j-1]:continue
            step=change(o,u,v,t)
            if step:
                yield from visit(*step[:3],pending[:j]+pending[j+1:],goal,path+[(t,o,u,v)])
    for p in permutations('2345'):
        tail=''.join(p)
        yield from visit('1'+tail,-1,1,tuple(t for t in events if t!='S1'),tail+'1',[('S1','1'+tail[::-1],1,-1)])

words={w for w in multisets(1,'last') if not any(t[1:] in ('13','23') for t in w)}
counts=Counter()
h=Counter()
for w in sorted(words):
    for path in walks(w):
        h[0]+=1
        if not eligible(path):continue
        h[1]+=1
        if not winding(path):continue
        h[2]+=1
        key=tuple(t for t in w if t[0]=='B')
        counts[key]+=1
print("Multisets:",len(words),"traversals:",h[0],"signs:",h[1],"real degrees:",h[2])
print("Surviving multisets of real pair marks:",len(counts))
assert len(words)==315 and h=={0:1156,1:232,2:200}
expected={}
for e in ['14','15','24','25']:
    base=['B'+e,'B'+e,'B34','B35']
    for extra,n in [([],6),(['B12']*2,38),(['B3'+e[1]]*2,6)]:
        expected[tuple(sorted(base+extra))]=n
assert counts==expected
