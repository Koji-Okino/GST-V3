"""Minimum background local rewrite cost for GST v3.35.

The objective excludes the retained record and exchanges of distinct records.
Only the five counts and requested endpoint/path choices are preserved.
"""
from pathlib import Path
from functools import cache
from itertools import combinations, product
import json
import criterion as C
import records as R
import path_pairs as P
import construct as K

ROOT=Path(__file__).resolve().parents[1]
F=((0,3),(1,4))
B=tuple((j,i) for i,j in F)
ENDPOINTS=tuple(product((72,73),(281,282)))

def weight(t,h):
    a,b,c,e,f=t
    return a*(h-a)+c*f+b*e

@cache
def options(rec):
    return tuple((tuple(o['counts']),weight(o['counts'],R.CAP[rec])) for o in R.record_data(rec)['options'])

@cache
def small_options(rec,cost):
    return tuple(t for t,w in options(rec) if w==cost)

@cache
def scenarios():
    out=[]
    for size in (1,2,3):
        for recs in combinations(R.RECORDS,size):
            for costs in product(range(1,4),repeat=size):
                if sum(costs)>3:continue
                parts=[small_options(r,w) for r,w in zip(recs,costs)]
                if any(not x for x in parts):continue
                sums=tuple(sorted({tuple(map(sum,zip(*x))) for x in product(*parts)}))
                out.append((recs,costs,sums))
    assert len(out)==69 and sum(len(s) for r,c,s in out)==432
    return tuple(out)

def decide(t):
    t=tuple(t);old=C.closed(t)
    out=dict(profile=t,status=old['status'],minimum_local_rewrites=None,
             optimal_changed_records=None,optimal_record3_pairs=[])
    if old['status']=='matching':
        out.update(minimum_local_rewrites=0,optimal_changed_records=[])
    elif old['status']=='one_change':
        pairs=F if old['direction']=='forward_only' else B if old['direction']=='reverse_only' else F+B
        out.update(minimum_local_rewrites=3,optimal_changed_records=[3],
                   optimal_record3_pairs=sorted(pairs),required_record3_interval=[273,247],
                   available_direction=old['direction'])
    return out

@cache
def witness(t,pair):
    t,pair=tuple(t),tuple(pair)
    if pair not in decide(t)['optimal_record3_pairs']:return None
    direction='forward' if pair in F else 'reverse'
    index,*groups=K.witness(t,direction)
    original=(0,3) if direction=='forward' else (3,0)
    u=P.local_table()[0][8*original[0]+original[1]][index][0]
    target=P.local_table()[0][8*pair[0]+pair[1]]
    newindex=next(i for i,(v,m) in enumerate(target) if v==u)
    assert weight(u,4)==3
    return newindex,*groups

def local_cost(obj):
    cost=0;changed=[]
    for r,(u,v,p,q) in obj['intervals'].items():
        if r=='6':continue
        if p!=q:changed.append(int(r))
        _,_,words=R.event_poset(u,v)
        rank={e:i for i,e in enumerate(words[q])}
        cost+=sum(rank[x]>rank[y] for x,y in combinations(words[p],2))
    return cost,sorted(changed)

def history(t,pair=None,retained=(497,2,139),endpoints=(72,281),record3_lower=247,saved=None):
    t,retained,endpoints=tuple(t),tuple(retained),tuple(endpoints)
    d=decide(t)
    if retained not in P.UNIVERSAL:raise ValueError('outside_retained_pair_domain')
    if endpoints not in ENDPOINTS or record3_lower not in (247,260):raise ValueError('outside_endpoint_domain')
    if d['status']=='matching':
        if pair not in (None,(0,0),[0,0]):raise ValueError('matching_profile_requires_equal_paths')
        obj=K.matching_history(t,retained)
        obj['intervals']['3'][1]=record3_lower
    elif d['status']=='one_change':
        if record3_lower!=247:raise ValueError('requested_endpoint_has_no_cost3_realization')
        pair=tuple(pair) if pair is not None else tuple(d['optimal_record3_pairs'][0])
        w=witness(t,pair) if saved is None else saved
        if w is None:raise ValueError('requested_pair_is_not_optimal')
        obj=P.build_history(t,pair,w,retained)
    else:raise ValueError(d['status'])
    # Matching paths on the alternative endpoints have the same lengths.
    # Keeping the record word preserves every cut and the five aggregate counts.
    obj['intervals']['17'][1]=endpoints[0]
    obj['intervals']['18'][1]=endpoints[1]
    cost,changed=local_cost(obj)
    assert cost==d['minimum_local_rewrites'] and changed==d['optimal_changed_records']
    return obj

def realize(t,pair=None,retained=(497,2,139),endpoints=(72,281),record3_lower=247):
    answer=decide(t)
    if answer['status'] in ('impossible','outside_domain'):return answer
    try:obj=history(t,pair,retained,endpoints,record3_lower)
    except ValueError as e:return dict(status=str(e),profile=tuple(t))
    classified=P.classify(obj);assert classified['universal']
    answer.update(history=obj,retained_pair=retained,other_endpoints=endpoints,
                  realized_local_rewrites=local_cost(obj)[0],classification=classified)
    return answer

def examples():
    requests=[dict(t=(21,14,14,5,7),pair=p) for p in F+B]
    requests += [dict(t=(21,15,15,5,6),pair=(0,4)),
                 dict(t=(21,15,15,5,6),pair=(3,0)),
                 dict(t=(18,15,15,8,3),pair=(4,1)),
                 dict(t=(21,14,14,5,7),record3_lower=260)]
    requests += [dict(t=(21,14,14,5,7),pair=(1,4),endpoints=e,retained=(443,2,373)) for e in ENDPOINTS]
    requests += [dict(t=(20,21,20,0,0),record3_lower=260,endpoints=(73,282)),
                 dict(t=(20,20,19,1,1)),dict(t=(0,0,0,0,0))]
    return [dict(request=r,result=realize(**r)) for r in requests]

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('profile',nargs=5,type=int);p.add_argument('--pair',nargs=2,type=int)
    p.add_argument('--retained-pair',nargs=3,type=int,default=[497,2,139])
    p.add_argument('--endpoints',nargs=2,type=int,default=[72,281])
    p.add_argument('--record3-lower',type=int,default=247);p.add_argument('--out',type=Path)
    a=p.parse_args();result=realize(a.profile,a.pair,a.retained_pair,a.endpoints,a.record3_lower)
    if a.out and 'history' in result:
        a.out.write_text(json.dumps(result.pop('history'),indent=2,sort_keys=True)+'\n')
        result['history_file']=str(a.out)
    print(json.dumps(result,indent=2,sort_keys=True))
