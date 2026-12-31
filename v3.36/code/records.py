"""Record-local options and an independent single-change subset-sum criterion."""
from model import *
import fixed

RECORDS=tuple(CAP);FULL=(1<<len(RECORDS))-1

def zero_cost(t,k):
    a,b,c,e,f=t
    return (a==k and b==e==0 and (c==0 or f==0)) or (a==0 and c==f==0 and (b==0 or e==0))

@cache
def record_data(rec,lower=None):
    u,v=CANON[rec];v=v if lower is None else lower
    word,rel,words=event_poset(u,v);comps=[]
    for part in connected(len(word),rel):
        ids={j:i for i,j in enumerate(part)}
        subrel=[(ids[i],ids[j]) for i,j in rel if i in ids and j in ids]
        comps.append(dict(events=[word[i] for i in part],relations=subrel,options=local_options(len(part),subrel)))
    states={(0,)*5:[]}
    for comp in comps:
        nxt={}
        for t,choices in states.items():
            for j,opt in enumerate(comp['options']):
                new=tuple(a+b for a,b in zip(t,opt['counts']));nxt.setdefault(new,choices+[j])
        states=nxt
    opts=[dict(counts=t,cost=int(not zero_cost(t,CAP[rec])),choices=ch) for t,ch in sorted(states.items())]
    return dict(record=rec,events=CAP[rec],upper=u,lower=v,components=comps,options=opts)

def export(path):
    with Path(path).open('w') as f:
        print(len(RECORDS),file=f)
        for rec in RECORDS:
            data=record_data(rec);print(rec,data['events'],len(data['options']),file=f)
            for o in data['options']:print(*o['counts'],o['cost'],file=f)

SUMS=fixed.SUMS
SUMBITS=tuple(sum(1<<s for s in fixed.submasks(mask)) for mask in range(FULL+1))
PARTITIONS={mask:{a:tuple(R for R in range(FULL+1) if R&mask==R and SUMS[R]==a) for a in range(SUMS[mask]+1)} for mask in [FULL]+[FULL^(1<<i) for i in range(9)]}

def first_sum(mask,lo,hi):
    if lo>hi:return None
    bits=SUMBITS[mask]&(((1<<(hi+1))-1)^((1<<lo)-1))
    return (bits&-bits).bit_length()-1 if bits else None

@cache
def matching_residual(mask,t):
    a,b,c,e,f=t;N=SUMS[mask]
    if min(t)<0 or a>N or c+f>a or b+e>N-a:return None
    for A in PARTITIONS[mask][a]:
        B=mask^A;sa=first_sum(A,c,a-f);sb=first_sum(B,b,N-a-e)
        if sa is not None and sb is not None:return A,fixed.submasks(A)[sa],fixed.submasks(B)[sb]
    return None

def single_change(t,rec,lower=None):
    mask=FULL^(1<<RECORDS.index(rec));data=record_data(rec,lower)
    for j,o in enumerate(data['options']):
        if not o['cost']:continue
        residual=tuple(a-b for a,b in zip(t,o['counts']))
        w=matching_residual(mask,residual)
        if w is not None:return j,*w
    return None

def chain_marks(mask,t,w,pair):
    A,AC,BC=w;B=mask^A;a,b,c,e,f=t;data=case(*pair);marks={}
    assert AC&A==AC and BC&B==BC and SUMS[A]==a
    for group,target,region,color in [(AC,c,'A',1),(A^AC,f,'A',2),(BC,b,'B',1),(B^BC,e,'B',2)]:
        for i,rec in enumerate(RECORDS):
            if not(group>>i&1):continue
            word,_,_=event_poset(*CANON[rec]);P=palette(data['H'],data['J'],region)
            take=min(target,len(word));target-=take
            for j,event in enumerate(word):marks[rec,event]=P[0 if j<len(word)-take else color]
        assert target==0
    return marks

def construct(t,rec=None,witness=None,pair=(497,2,139)):
    t=tuple(t)
    if rec is None:
        w=matching_residual(FULL,t) if witness is None else witness
        assert w is not None
        marks=chain_marks(FULL,t,w,pair)
    else:
        w=single_change(t,rec) if witness is None else witness
        assert w is not None
        j,*groups=w;data=record_data(rec);o=data['options'][j];assert o['cost']==1
        residual=tuple(a-b for a,b in zip(t,o['counts']))
        mask=FULL^(1<<RECORDS.index(rec));marks=chain_marks(mask,residual,groups,pair)
        local=case(*pair)
        for comp,choice in zip(data['components'],o['choices']):
            option=comp['options'][choice];colors=option['colors'];P=palette(local['H'],local['J'],option['region'])
            selected={i for i,c in enumerate(colors) if c}
            lower={i for i,j in comp['relations'] if j in selected and i not in selected}
            for i,event in enumerate(comp['events']):marks[rec,event]=P[colors[i] if colors[i] else (0 if i in lower else 3)]
    verify_marks(marks,t,*pair);obj=actual_history(marks,*pair)
    changed=sorted(int(k) for k,x in obj['intervals'].items() if k!='6' and x[2]!=x[3])
    assert changed==([] if rec is None else [rec]),changed
    return obj

def background_check():
    rows=[];total=0;endpoints=1
    for rec,source in enumerate(src['III']):
        if rec==6:continue
        maximum=0;best=[]
        for u,v in sorted(below(source)):
            heights={len(t)-1 for t in paths(u,v)}
            if len(heights)!=1:continue
            h=next(iter(heights))
            if h>maximum:maximum=h;best=[]
            if h==maximum:best.append((u,v))
        if not maximum:assert best==[(source,source)];continue
        assert maximum==CAP[rec];total+=maximum;endpoints*=len(best)
        canon={tuple(o['counts']):o['cost'] for o in record_data(rec)['options']}
        opts=[]
        for u,v in best:
            assert u==CANON[rec][0] and kind(u,v)=='D'
            cw,cr,_=event_poset(*CANON[rec]);aw,ar,_=event_poset(u,v)
            assert len(cw)==len(aw) and set(cr)<=set(ar)
            alt={tuple(o['counts']):o['cost'] for o in record_data(rec,v)['options']}
            assert all(t in canon and canon[t]<=c for t,c in alt.items())
            opts.append(dict(upper=u,lower=v,local_profiles=len(alt),zero_cost_profiles=sum(c==0 for c in alt.values()),dominated_by_canonical=True,
                             canonical_event_word=cw,alternative_event_word=aw,canonical_relations=cr,alternative_relations=ar))
        rows.append(dict(record=rec,events=maximum,options=opts))
    assert total==41 and endpoints==8
    return dict(records=rows,total_events=total,endpoint_configurations=endpoints)
