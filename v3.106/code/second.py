"""Second integer check using the indicator bits and permutation minors of v3.105.
Do not import the primary height or pencil code. Reconstruct each row using
sparse dictionaries and the intersection lists, then check the stored witnesses.
"""
import limit
import json
from recheck import ROOT,LABELS,ORDER,Q,independent,span,table
from collections import Counter
from itertools import combinations,permutations

def subspaces(d):
    ans=set()
    for part in combinations(LABELS,d):
        u=''.join(part)
        if independent(u):ans.add(''.join(sorted(span(u))))
    return sorted(ans)
L,W=subspaces(2),subspaces(3)
assert (len(L),len(W))==(52,45)
def deg(u):return len(u)+sum(x in Q for x in u)
def forms(v,e):
    m=dict(zip(ORDER,map(int,v)))
    active=''.join(x for x in m if m[x])
    def moving(u):return sum(m.get(x,0) for x in u)
    def f(l):return deg(l)+moving(l)
    if max(map(f,L))==9:return None
    pool={}
    def put(key,plus,minus,rhs):
        c=Counter(plus)
        c.subtract(minus)
        c['rhs']=-rhs
        pool[key]=c
    def split(w):return [x for x in w if x in active]
    for x in active:put('pos.'+x,[x],[],1)
    put('identity',split('HJNO'),split('IL'),0)
    for w in W:
        best=min((l for l in L if set(l)<=set(w)),key=lambda l:(-f(l),l))
        put('lower.'+w+'.'+best,[w],split(w),int(deg(w)<f(best)))
        if deg(w)==9:put('upper.'+w,split(w),[w],0)
    for a,b in permutations(W,2):
        c=''.join(x for x in a if x in b)
        # s_a + epsilon*[F in a] is deg(a)-moving(a).
        if c in L and deg(a)-moving(a)<deg(c):put('arrow.'+a+'.'+b,[a],[b],0)
    return set(active)|set(W),pool

cert=json.loads((ROOT/'data/heights.json').read_text())
_,*rows=table('results/decision.tsv')
base={(e,v):f for e,v,f,t in table('results/final.tsv')[1:] if t=='retained'}
_,*pencils=table('results/pencil.tsv')
centers={(e,v):c for v,e,c,*_ in pencils}
assert len(rows)==len(base)==len(centers)==141
states=Counter()
for e,v,f,t,z in rows:
    assert f==base.pop((e,v))
    p=forms(v,int(e))
    if p is None:
        assert centers[e,v]!='-' and t=='pencil' and v not in cert
    else:
        assert centers[e,v]=='-'
        coords,ineq=p
        h=cert.pop(v)
        assert len(h)==int(z)
        if t=='retained':
            assert set(h)==coords
            h['rhs']=1
            for c in ineq.values():
                assert sum(h[x]*w for x,w in c.items())>=0
        else:
            assert t=='height'
            tot=Counter()
            for row,n in h.items():
                assert type(n)==int and n>0
                tot.update({k:n*d for k,d in ineq[row].items()})
            assert tot.pop('rhs')<0 and not any(tot.values())
    states[t]+=1
assert not base and not cert
assert table('results/remaining.tsv')[1:]==[r for r in rows if r[3]=='retained']
assert states=={'pencil':37,'height':35,'retained':69}
print('Second check with permutation minors and sparse rows.')
print('141 inputs, 37 pencil classifications, 35 contradictions and 69 feasible assignments.')
