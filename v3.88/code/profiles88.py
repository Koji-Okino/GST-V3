"""Exact degree enumeration for GST v3.88. Labels are numbered 0,...,4 internally."""
import resource
soft,hard=resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS,(min(x for x in (soft,hard,27_500_000_000) if x>=0),hard))
if not __debug__: raise RuntimeError("Enable assertions")
from itertools import *
from collections import Counter
V=tuple(range(5))
E=list(combinations(V,2)); S=[(i,) for i in V]+E
L=list(permutations(V))
maps=[tuple(S.index(tuple(sorted(p[i] for i in e))) for e in S) for p in L]
planes=list({tuple(i*(1 if next(j for j in h if j)>0 else -1) for i in h) for v in [(1,-1,0,0,0),(1,1,-1,-1,0),(-2,-1,1,1,1)] for h in permutations(v)})
I=[[i for i,e in enumerate(S) if sum(h[j] for j in e)==0] for h in planes]
def calc():
 for d in range(1,6):
    for ss0 in combinations_with_replacement(range(5),d):
        s=tuple(ss0.count(i) for i in V)
        if tuple(sorted(s,reverse=True))!=s:continue
        perm=[p for p in maps if tuple(s[i] for i in p[:5])==s]
        D=[[l for l,t in enumerate(E) if not set(t)&set(e)] for e in E]
        for a in product([0,1],repeat=4):
            y=(0,)+a
            qq=[y[i]^y[j] for i,j in E]
            if sum(qq)>14-2*d: continue
            for xr in combinations_with_replacement(range(10),(14-2*d-sum(qq))//2):
                q=[qq[i]+2*xr.count(i) for i in range(10)]
                m=[4-s[i]-s[j]-sum(q[r] for r in D[h])//2 for h,(i,j) in enumerate(E)]
                if min(m)<0: continue
                f=s+tuple(m)
                if any(sum(f[i] for i in p)>9 for p in I):continue
                if any(tuple(f[i] for i in p)<f for p in perm): continue
                yield f,q
assert len(I)==45
Q=[]
for a,b,c,d in combinations(V,4):
    Q.append((((a,b),(c,d)),((a,c),(b,d)),((a,d),(b,c))))

def stage(f,qs):
    w=dict(zip(S,f))
    d=sum(f[:5])
    q={e:9-sum(w[t] for t in S if len(set(t)&set(e))!=1) for e in E}
    assert list(q.values())==qs and sum(f)==19
    if d==1: return 'one'
    for match in Q:
        if not any(q[e] for m in match for e in m) and not any(
                all(w[e]%2==0 for e in m) for m in match): return 'quartet'
    assert f[:5]==(1,)*d+(0,)*(5-d)
    if d==2:
        if w[0,1]==0: return 'missing12'
        if w[0,1]==1 and any(q[i,a]%2 for i in (0,1) for a in (2,3,4)):return 'cross'
    if d in (2,3):
        for i,j in E:
            if w[i,j] or w[i,]+w[j,]!=d-1: continue
            a,b=[a for a in V if a not in (i,j) and not w[a,]]
            if w[a,b]<4:return 'fourth'
            if 2*w[a,b]+sum(w[e] for e in E if len(set(e)&{a,b})==1)>18:return 'cone'
    return 'orders'

def generate():
    result={}
    for f,q in calc():
        p=''.join(map(str,f))
        assert p not in result
        result[p]=(''.join(map(str,q)),stage(f,q))
    return dict(sorted(result.items()))

if __name__=='__main__':
    for p,(q,s) in generate().items():
        print(p,q,s)
