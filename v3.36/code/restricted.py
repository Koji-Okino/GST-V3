"""Exact local cost with record 3 matched; no supplied history is preserved."""
from pathlib import Path
from functools import cache
from itertools import combinations,product
import json
import criterion as C
import records as R
import optimal as O
import path_pairs as P

ROOT=Path(__file__).resolve().parents[1]
SPECIAL=(21,14,14,5,7)
ENDPOINTS=tuple(product((247,260),(72,73),(281,282)))
SUPPORTS={1:(7,),2:(17,),3:(7,17)}
ACTIVE=(2,7,12,15,17)

def decide(t):
    t=tuple(t)
    if not C.in_domain(t):return dict(status='outside_domain',minimum_local_rewrites=None,optimal_changed_sets=[])
    a,b,c,e,f=t
    A=lambda k:c+f==a and f==k
    B=lambda k:b+e==41-a and e==k
    if A(1) or B(1) or (A(3) and B(3)):
        return dict(status='impossible_with_record3_matched',minimum_local_rewrites=None,optimal_changed_sets=[])
    if t==SPECIAL:cost,sets=5,[(7,),(17,)]
    elif (A(3) or A(5)) and (B(3) or B(5)):cost,sets=22,[(7,17)]
    elif A(3) or B(3):cost,sets=12,[(7,)]
    elif A(5) or B(5):cost,sets=10,[(17,)]
    else:cost,sets=0,[()]
    return dict(status='matching' if not cost else 'positive_cost',minimum_local_rewrites=cost,optimal_changed_sets=sets)

def family_mask(t):
    d=decide(t);return sum(1 << (int(7 in S)+2*int(17 in S)) for S in d['optimal_changed_sets'])

@cache
def local_options(rec,cost):
    return tuple((i,tuple(o['counts'])) for i,o in enumerate(R.record_data(rec)['options'])
                 if O.weight(o['counts'],R.CAP[rec])==cost)

@cache
def capacities(S):
    return C.Capacities([R.CAP[r] for r in R.RECORDS if r not in S])

def mask_witness(S,word):
    A=AC=BC=0
    for r,color in zip((r for r in R.RECORDS if r not in S),word):
        bit=1<<R.RECORDS.index(r)
        if color in (0,1):A|=bit
        if color==0:AC|=bit
        if color==2:BC|=bit
    return A,AC,BC

@cache
def witness(t,support):
    t=tuple(t);S=SUPPORTS[support];d=decide(t)
    if S not in d['optimal_changed_sets']:return None
    weights=(12,10) if support==3 else (d['minimum_local_rewrites'],)
    for choices in product(*(local_options(r,w) for r,w in zip(S,weights))):
        residual=tuple(t[i]-sum(x[1][i] for x in choices) for i in range(5))
        got=capacities(S).witness(residual)
        if got is not None:
            indices={r:x[0] for r,x in zip(S,choices)}
            return indices.get(7,65535),indices.get(17,65535),*mask_witness(S,got[1])
    raise AssertionError(('missing optimum witness',t,support))

def actual_history(marks,retained,endpoints):
    """Use the two lexicographic orders from the exact local-cost lemma."""
    v,p,q=retained;H=R.case(v,p,q)['H'];intervals={'6':[571,v,p,q]};ordered=[]
    lower=dict(zip((3,17,18),endpoints))
    for side in (0,1):
        rows=[]
        for rec,(u,canonical) in R.CANON.items():
            word,rel,words=R.event_poset(u,canonical);rank={e:i for i,e in enumerate(word)}
            seq=tuple(sorted(word,key=lambda e:(marks[rec,e][side],marks[rec,e][1-side],rank[e])))
            target=lower.get(rec,canonical);target_word,_,target_words=R.event_poset(u,target)
            translated=tuple(target_word[rank[e]] for e in seq)
            path=target_words.index(translated)
            if side==0:intervals[str(rec)]=[u,target,path,None]
            else:intervals[str(rec)][3]=path
            rows.extend((marks[rec,e][side],rec,k) for k,e in enumerate(seq))
        ordered.append(sorted(rows))
    obj=dict(ideal='III',digits={},intervals=intervals)
    for side,name in enumerate(('first','second')):
        word=[]
        for cut in range(H+1):
            word.extend(rec for c,rec,k in ordered[side] if c==cut)
            if cut<H:word.append(6)
        obj[name]=word
    return obj

def history(t,support=None,retained=(497,2,139),endpoints=(247,72,281),saved=None):
    t,retained,endpoints=tuple(t),tuple(retained),tuple(endpoints);d=decide(t)
    if retained not in P.UNIVERSAL:raise ValueError('outside_retained_pair_domain')
    if endpoints not in ENDPOINTS:raise ValueError('outside_endpoint_domain')
    if d['minimum_local_rewrites'] is None:raise ValueError(d['status'])
    if d['minimum_local_rewrites']==0:
        if support not in (None,0):raise ValueError('matching_profile_requires_empty_support')
        groups=R.matching_residual(R.FULL,t);assert groups is not None
        marks=R.chain_marks(R.FULL,t,groups,retained);S=()
    else:
        if support is None:
            S=d['optimal_changed_sets'][0];support=int(7 in S)+2*int(17 in S)
        if support not in SUPPORTS or SUPPORTS[support] not in d['optimal_changed_sets']:
            raise ValueError('requested_support_is_not_optimal')
        S=SUPPORTS[support];cert=witness(t,support) if saved is None else tuple(saved)
        assert cert is not None
        idx7,idx17,*groups=cert;indices={7:idx7,17:idx17}
        opts={r:R.record_data(r)['options'][indices[r]] for r in S}
        residual=tuple(t[i]-sum(o['counts'][i] for o in opts.values()) for i in range(5))
        mask=R.FULL^sum(1<<R.RECORDS.index(r) for r in S)
        marks=R.chain_marks(mask,residual,groups,retained);geometry=R.case(*retained)
        for r in S:
            local=R.record_data(r)
            for comp,choice in zip(local['components'],opts[r]['choices']):
                option=comp['options'][choice];colors=option['colors']
                pal=R.palette(geometry['H'],geometry['J'],option['region'])
                selected={i for i,c in enumerate(colors) if c}
                lower={i for i,j in comp['relations'] if j in selected and i not in selected}
                for i,event in enumerate(comp['events']):marks[r,event]=pal[colors[i] if colors[i] else 0 if i in lower else 3]
    R.verify_marks(marks,t,*retained)
    obj=actual_history(marks,retained,endpoints)
    assert obj['intervals']['3'][2]==obj['intervals']['3'][3]
    assert O.local_cost(obj)==(d['minimum_local_rewrites'],list(S))
    return obj

def realize(t,support=None,retained=(497,2,139),endpoints=(247,72,281)):
    result=dict(profile=tuple(t),**decide(t))
    if result['minimum_local_rewrites'] is None:return result
    try:obj=history(t,support,retained,endpoints)
    except ValueError as err:return dict(profile=tuple(t),status=str(err))
    answer=P.classify(obj);assert answer['universal']
    assert tuple(answer['statistics'][k] for k in ('a','b','c','e','f'))==tuple(t)
    result.update(history=obj,classification=answer,local_cost=O.local_cost(obj)[0])
    return result

def special_scenarios():
    rows=[]
    for size in range(1,6):
        for S in combinations(ACTIVE,size):
            cap=capacities(S)
            for W in product(range(1,6),repeat=size):
                if sum(W)>5:continue
                parts=[local_options(r,w) for r,w in zip(S,W)]
                if not all(parts):continue
                sums=sorted({tuple(sum(o[1][i] for o in choices) for i in range(5)) for choices in product(*parts)})
                count=sum(cap.count(tuple(x-y for x,y in zip(SPECIAL,u))) for u in sums)
                rows.append((S,W,len(sums),count))
    return rows

def examples():
    requests=[dict(t=SPECIAL,support=s) for s in (1,2,3)]
    requests += [dict(t=(17,19,14,5,3),support=3,endpoints=ep) for ep in ENDPOINTS]
    requests += [dict(t=(17,19,14,5,3),support=1),dict(t=(17,21,14,3,3)),
                 dict(t=(20,20,19,1,1)),dict(t=(20,21,20,0,0)),dict(t=(0,0,0,0,0))]
    return [dict(request=r,result=realize(**r)) for r in requests]

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('profile',nargs=5,type=int)
    p.add_argument('--support',type=int,choices=(0,1,2,3));p.add_argument('--retained-pair',nargs=3,type=int,default=[497,2,139])
    p.add_argument('--endpoints',nargs=3,type=int,default=[247,72,281]);p.add_argument('--out',type=Path)
    a=p.parse_args();result=realize(a.profile,a.support,a.retained_pair,a.endpoints)
    if a.out and 'history' in result:
        a.out.write_text(json.dumps(result.pop('history'),indent=2,sort_keys=True)+'\n');result['history_file']=str(a.out)
    print(json.dumps(result,indent=2,sort_keys=True))
