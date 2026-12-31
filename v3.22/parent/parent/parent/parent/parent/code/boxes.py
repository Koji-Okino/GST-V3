"""Upper bounds from the active v3.15 options and proved local exclusions."""
import json, sys, resource
from pathlib import Path
from itertools import product, combinations
from functools import cache
from math import prod,isqrt
from collections import Counter,defaultdict
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'parent/previous'))
import profiles as old
if not __debug__: raise RuntimeError('Keep assertions enabled')
if hasattr(sys,'set_int_max_str_digits'):sys.set_int_max_str_digits(0)
def load(name):
    return json.loads((root/name).read_bytes())
def emit(name,obj):
    b=(json.dumps(obj,indent=2,sort_keys=True)+'\n').encode()
    if '--write' in sys.argv:(root/name).write_bytes(b)
    assert (root/name).read_bytes()==b,name
    print('PASS',name,flush=True)
P=load('parent/previous/data/profiles.json')
V=old.V
active=set(P['possible'])
groups=old.ORDER
opts={k:[old.G[k][i] for i in P['options_used'][k]] for k in groups}
support={k:set(sum(ts,())) for k,ts in opts.items()}
A=('T0','Q21','Q11','T1','Q19')
B=('Q4','Q13','Q16')
C=tuple(k for k in groups if k not in A+B)
assert len(old.FIXED)==47 and len(active)==139
assert set(old.FIXED).union(*support.values())==active
assert sum(map(len,support.values()))+47==len(active)
def nonempty(s):
    s=sorted(s)
    for d in range(1,len(s)+1):yield from combinations(s,d)
def boxrow(*sets):
    return tuple(sorted(tuple(sorted(a)) for a in sets))
def raw(k):
    # A two-record group gives an unoriented complete bipartite subgraph.
    if len(opts[k][0])==1:return {(x,) for x in nonempty(support[k])}
    adj=defaultdict(set)
    for i,j in opts[k]:
        adj[i].add(j)
        adj[j].add(i)
    out=set()
    for d in range(1,isqrt(len(opts[k]))+1):
        for x in combinations(sorted(support[k]),d):
            common=set.intersection(*(adj[j] for j in x))
            for y in nonempty(common):
                if len(y)>=d:out.add(boxrow(x,y))
    return out

@cache
def union(a):return frozenset().union(*(V[j] for j in a))
@cache
def closed(a):
    u=union(a)
    return tuple(j for j in sorted(active) if V[j]<=u)==a
def private(q,keys):
    allowed=set().union(*(support[k] for k in keys))
    answers={j for j in active if not V[j]&q}
    return bool(answers) and answers<=allowed

# The two queries are specified by the 17 cells outside I.
extra=[old.I|set(t) for t in [
(2,4,10,11,12,13,16,18,38,60,61,62,66,71,79,96,98),
(11,12,13,16,17,18,21,38,60,61,62,66,71,79,96,101,102)]]
rules={k:[(frozenset(w),frozenset(r)) for w,r in v] for k,v in load('data/exclusions.json').items()}
def local(k):
    if k[0]=='T':return [old.Q[i] for i in old.TRIPLES[int(k[-1])]]
    if k=='Q4':
        qs=extra+[q for q in old.TESTS if private(q,[k])]
        return qs+[old.Q[4]|{i} for i in sorted(old.ALL-old.H[4])]
    if k[0]=='Q':return [old.Q[int(k[1:])]]
    return []
def weight(t):return prod(map(len,t))
def acceptable(t,k,queries):
    bad=[union(s) for s in t]
    for i,v in enumerate(bad):
        req=set(old.I)
        for q in queries:
            if len(t)==1 or q&bad[1-i]:req.update(q)
        if v&req or any(w<=v and r<=req for w,r in rules.get(k,[])):
            return False
        if k=='Q19' and {27,72}<=v:
            # The 37th exclusion forces failure of cell 63. This may
            # expose another endpoint, which must already be in the side.
            assert (frozenset({27,72}),frozenset(old.Q[19]|{63})) in rules[k]
            if any(V[j]<=v|{63} and j not in t[i] for j in support[k]):
                return False
    return True

def screen(k):
    rows=raw(k)
    qs=local(k)
    assert all(len(q)<=38 and old.I<=q and private(q,[k]) for q in qs)
    clean=[t for t in rows if all(map(closed,t))]
    kept=sorted(t for t in clean if acceptable(t,k,qs))
    return kept,[len(rows),len(clean),len(kept)]

def tests(keys):
    return [i for i,q in enumerate(old.TESTS) if private(q,keys)]
def covers(t,q):return any(not union(a)&q for a in t)
def block(keys,rows):
    # Compress prefixes having the same tests solved and the same degree.
    js=tests(keys)
    start={(0,1):(1, [()])}
    for k in keys:
        nxt={}
        for t in rows[k]:
            f=sum(1<<i for i in js if covers(t,old.TESTS[i]))
            for (m,d),(n,seq) in start.items():
                z=m|f,d*weight(t)
                count,wit=nxt.get(z,(0,[]))
                if len(wit)<64:wit.extend(x+(t,) for x in seq[:64-len(wit)])
                nxt[z]=(count+n,wit)
        start=nxt
    target=sum(1<<i for i in js)
    return {d:v for (m,d),v in start.items() if m==target}

def shape(t):
    return tuple(sorted(len(a) for a in t if len(a)>1))

def join(a,b):
    return tuple(sorted(a+b))

def shapes(keys,rows):
    js=tests(keys)
    pool={(0,())}
    for k in keys:
        layer={(sum(1<<i for i in js if covers(t,old.TESTS[i])),shape(t)) for t in rows[k]}
        pool={(m|f,join(g,h)) for m,g in pool for f,h in layer}
    target=sum(1<<i for i in js)
    return {g for m,g in pool if m==target}

def compute(verbose=True):
    rows={}; stats={}
    for k in groups:
        rows[k],sizes=screen(k)
        stats[k]=dict(sizes=sizes,degrees=sorted(set(map(weight,rows[k]))))
        if verbose:print(k,sizes,stats[k]['degrees'])
    parts={}; spectrum={1}; allshapes={()}
    fam=[{}]
    for name,keys in [('A',A),('B',B)]+[(k,(k,)) for k in C]:
        levels=block(keys,rows)
        best=max(levels)
        n,seq=levels[best]
        assert len(seq)==n
        if verbose:print(name,tests(keys),sorted(levels),best,n)
        parts[name]=dict(groups=list(keys),tests=tests(keys),counts={d:t[0] for d,t in levels.items()},maximizers=sorted(seq))
        sh=shapes(keys,rows)
        assert {prod(s) for s in sh}==set(levels)
        parts[name]['shapes']=sorted(sh)
        allshapes={join(a,b) for a in allshapes for b in sh}
        fam=[dict(x,**dict(zip(keys,y))) for x in fam for y in seq]
        spectrum={i*j for i in spectrum for j in levels}
    if verbose:print('degree',max(spectrum),'families',len(fam),'spectrum',len(spectrum))
    assert all(prod(weight(x[k]) for k in groups)==max(spectrum) for x in fam)
    assert {prod(s) for s in allshapes}==spectrum
    joint={(len(g),prod(g)) for g in allshapes}
    assert (len(allshapes),len(spectrum),len(joint),max(spectrum),len(fam))==(1225,158,621,819200,128)
    if verbose:print('shapes',len(allshapes),'joint pairs',len(joint))
    return dict(local=stats,parts=parts,upper_spectrum=sorted(spectrum),max_degree=max(spectrum),
                shape_list=sorted(allshapes),joint_pairs=len(joint),families=len(fam)),fam,rows
if __name__=='__main__':
    data,fam,rows=compute()
    print('largest shape length',max(map(len,data['shape_list'])))
    emit('data/upper.json',data)
