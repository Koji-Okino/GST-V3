"""Classify an actual pair of histories without selecting a rule system.

Usage: python3 -B code/query.py history.json
       python3 -B code/query.py --example balanced
Uses the GST v3.26 JSON format. The digits field is irrelevant to universality.
Validates the one-retained-record scope; unsupported inputs are not classified.
"""
from graphs import *
import sys


def classify(obj):
    ideal=obj['ideal'];assert ideal in src
    intervals={int(k):v for k,v in obj['intervals'].items()}
    local={};nongraded=[];event_words={}
    for rec,(u,v,p,q) in intervals.items():
        assert 0<=rec<65 and (u,v) in below(src[ideal][rec])
        T=paths(u,v);assert 0<=p<len(T) and 0<=q<len(T)
        local[rec]=(T[p],T[q]);cls=kind(u,v)
        if cls=='N':nongraded.append(rec)
        elif cls=='D':
            labeling=code(u,v)
            event_words[rec]=[
                [(rec,next(iter(labeling[y]-labeling[x]))) for x,y in zip(t,t[1:])]
                for t in local[rec]]
        elif p==q:
            event_words[rec]=[[(rec,j) for j in range(len(T[p])-1)]]*2
        else:return dict(status='outside_scope',reason='A nongraded interval and unmatched non-event background cannot be combined here.')
    if len(nongraded)!=1:return dict(status='outside_scope',reason='Exactly one nongraded interval must be retained.')
    retained=nongraded[0];cutmaps=[];orders=[]
    for side,name in enumerate(('first','second')):
        word=obj[name];count=Counter(word)
        assert set(count)<=set(intervals)
        assert all(count[rec]==len(local[rec][side])-1 for rec in intervals)
        used=Counter();cut=0;marks={};order=[]
        for rec in word:
            if rec==retained:cut+=1
            else:
                event=event_words[rec][side][used[rec]];used[rec]+=1
                assert event not in marks;marks[event]=cut;order.append(event)
        cutmaps.append(marks);orders.append(order)
    assert set(cutmaps[0])==set(cutmaps[1])
    u,v,p,q=intervals[retained]
    if ideal!='III' or retained!=6 or u!=571:
        return dict(status='classified',universal=False,reason='The local pair is outside the twenty universal pairs.')
    reverse=False
    if (v,p,q) not in UNIVERSAL and (v,q,p) in UNIVERSAL:
        p,q=q,p;cutmaps.reverse();orders.reverse();reverse=True
    if (v,p,q) not in UNIVERSAL:
        return dict(status='classified',universal=False,reason='The local pair is outside the twenty universal pairs.')
    marks=Counter((cutmaps[0][event],cutmaps[1][event]) for event in cutmaps[0])
    c=case(v,p,q);stats=statistics(c,marks);yes=qualifies(c,marks)
    out=dict(status='classified',universal=yes,pair=[v,p,q],reversed=reverse,statistics=stats)
    if yes:
        rank={x:i for i,x in enumerate(orders[1])}
        K=sum(rank[x]>rank[y] for x,y in combinations(orders[0],2))
        out['distance_in_every_system']=K+c['t']+sum(n*c['matrix'][i][j] for (i,j),n in marks.items())
        out['inversions']=K
    return out


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    group=parser.add_mutually_exclusive_group(required=True)
    group.add_argument('history',nargs='?')
    group.add_argument('--example')
    args=parser.parse_args()
    if args.example:
        obj=next(x['input'] for x in load('examples/histories.json') if x['name']==args.example)
    else:obj=json.loads(Path(args.history).read_text())
    print(json.dumps(classify(obj),indent=2,sort_keys=True))
