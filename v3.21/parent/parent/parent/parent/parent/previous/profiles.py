"""Count, rank and recover reduced optimal violation profiles."""
import argparse
from collections import Counter
from functools import cache
from instance import *

G = groups()
ORDER = 'T0 Q22 T1 Q4 Q21 Q11 Q13 Q14 Q16 Q19 J79 J62a Q7 Q18 Q20'.split()
assert set(ORDER) == {key for key,opts in G.items() if len(opts)>1}
FIXED = sorted(set(range(21)) | {j for k in G if k not in ORDER for j in G[k][0]})
OLD = load('previous/upstream/records72.json')
OLDV = {frozenset(r['removed']) for r in OLD}
OLD14 = load('previous/evidence/records.json')
ALLMASK = (1<<len(TESTS))-1
def mask(opt):
    return sum(1<<j for j,q in enumerate(TESTS) if all(q & V[h] for h in opt))
FAIL = {key:[mask(t) for t in G[key]] for key in ORDER}
assert mask(FIXED)==ALLMASK
DEAD = [sum(1<<j for j in range(len(TESTS)) if all(m>>j&1 for key in ORDER[i:]
         for m in FAIL[key])) for i in range(len(ORDER)+1)]

def weight(t):
    return sum(len(V[x]) for x in t),sum(V[x] in OLDV for x in t)

@cache
def spectrum(i=0, live=ALLMASK):
    if live & DEAD[i]:
        return Counter()
    if i==len(ORDER):
        return Counter({weight(FIXED):1})
    key=ORDER[i]
    total=Counter()
    for opt,m in zip(G[key],FAIL[key]):
        a,b=weight(opt)
        for (c,d),n in spectrum(i+1, live&m).items():
            total[a+c,b+d]+=n
    return total

def size(i=0,live=ALLMASK,cost=None):
    return sum(n for (a,b),n in spectrum(i,live).items() if cost is None or a==cost)

def unrank(index, cost=None):
    if not 0<=index<size(cost=cost):
        raise ValueError('Index outside the requested class')
    live=ALLMASK
    chosen=list(FIXED)
    for i,k in enumerate(ORDER):
        for opt,m in zip(G[k],FAIL[k]):
            rem=None if cost is None else cost-weight(opt)[0]
            nc=size(i+1,live&m,rem)
            if index<nc:
                chosen.extend(opt)
                live &= m
                cost=rem
                break
            index-=nc
        else:
            raise AssertionError('No branch')
    assert index==live==0 and len(chosen)==len(set(chosen))==66
    return sorted(chosen)

def rank(ids, cost=None):
    chosen=set(ids)
    if len(ids)!=66 or len(chosen)!=66 or not chosen.issuperset(FIXED):
        raise ValueError('Supply 66 distinct record IDs including all fixed ones')
    live=ALLMASK
    pos=0
    for i,k in enumerate(ORDER):
        for opt,m in zip(G[k],FAIL[k]):
            rem=None if cost is None else cost-weight(opt)[0]
            if set(opt)<=chosen:
                live &= m
                cost=rem
                break
            pos+=size(i+1,live&m,rem)
        else:
            raise ValueError('Missing group choice')
    if live or (cost is not None and cost!=weight(FIXED)[0]):
        raise ValueError('Invalid profile or cost')
    return pos

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('index',type=int)
    p.add_argument('--six',action='store_true')
    p.add_argument('--cost',type=int,help='filter by the total violation count in this regime')
    p.add_argument('--labels',action='store_true',help='include all 45 labels for each record')
    p.add_argument('--query',nargs='*',type=int,help='give a witness for these cell IDs')
    o=p.parse_args()
    cost=None if o.cost is None else o.cost+int(o.six)
    try:
        ids=unrank(o.index,cost)
    except ValueError as exc:
        p.error(str(exc))
    if o.six:
        ids.remove(20)
    out=dict(index=o.index,regime='six' if o.six else 'any',class_size=size(cost=cost),
             record_ids=ids,total_violations=weight(ids)[0],shared_with_v313=weight(ids)[1])
    if o.labels:
        out['records']=[ROWS[j] for j in ids]
    if o.query is not None:
        q=set(o.query)
        if len(q)!=len(o.query) or not q<=ALL or len(q)>38-int(o.six):
            p.error('Use distinct cell IDs from 0 to 139 within the query bound')
        for j in ids:
            if q.isdisjoint(V[j]):
                out['answer']=dict(record_id=j,**ROWS[j])
                break
        else:
            out['answer']=dict(incompatible=True,catalogue_id=F.index(q|{139}))
    print(json.dumps(out))
if __name__=='__main__':
    main()
