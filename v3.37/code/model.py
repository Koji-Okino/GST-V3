"""Event posets, convex colorings and actual-history realizations for GST v3.31."""
from base import *
import base as _base
_base.code=cache(_base.code)
_base.kind=cache(_base.kind)
code,kind=_base.code,_base.kind
from graphs import UNIVERSAL,case,statistics,qualifies

CAP={2:4,3:4,7:7,12:4,14:2,15:9,16:2,17:7,18:2}
CANON={2:(441,435),3:(273,247),7:(383,255),12:(57,49),14:(289,287),
       15:(242,93),16:(47,45),17:(428,72),18:(285,281)}

@cache
def event_poset(u,v):
    labels=code(u,v);assert labels is not None
    words=tuple(tuple(next(iter(labels[y]-labels[x])) for x,y in zip(t,t[1:])) for t in paths(u,v))
    word=words[0]
    rel=tuple((i,j) for i,x in enumerate(word) for j,y in enumerate(word) if i!=j and V[x]>V[y])
    assert all(i<j for i,j in rel)
    assert len(set(words))==len(words)
    return word,rel,words


def connected(n,rel):
    remain=set(range(n));answer=[]
    while remain:
        part={min(remain)}
        while True:
            larger=part|{y for x,y in rel if x in part}|{x for x,y in rel if y in part}
            if larger==part:break
            part=larger
        remain-=part;answer.append(sorted(part))
    return answer


def valid_colors(colors,rel):
    # Nonzero colors are convex and have no comparable pair between them.
    if any(colors[i] and colors[j] and colors[i]!=colors[j] for i,j in rel):return False
    return not any(colors[i]==colors[k]!=0 and colors[j]!=colors[i]
                   for i,j in rel for jj,k in rel if j==jj)


def local_options(n,rel):
    found={}
    for colors in product(range(3),repeat=n):
        if valid_colors(colors,rel):found.setdefault((colors.count(1),colors.count(2)),colors)
    out=[]
    for (c,z),colors in sorted(found.items()):
        out.append(dict(region='A',counts=[n,0,c,0,z],colors=list(colors)))
        out.append(dict(region='B',counts=[0,c,0,z,0],colors=list(colors)))
    return out


@cache
def components():
    out=[]
    for rec,(u,v) in CANON.items():
        word,rel,_=event_poset(u,v)
        for part in connected(len(word),rel):
            indices={x:k for k,x in enumerate(part)}
            subrel=[(indices[i],indices[j]) for i,j in rel if i in indices and j in indices]
            out.append(dict(rec=rec,events=[word[x] for x in part],relations=subrel,
                            options=local_options(len(part),subrel)))
    assert len(out)==13 and sum(len(c['events']) for c in out)==41
    return out


def formal_profiles():
    out=[];total=0
    for a in range(42):
        for b in range(42-a):
            for c in range(a+1):
                for e in range(42-a-b):
                    for f in range(a-c+1):
                        total+=1
                        if 2*b>=a+e+2 and 2*c>=42-a+f:out.append((a,b,c,e,f))
    assert total==1370754 and len(out)==12656 and out==sorted(out)
    return out


def forbidden(t):
    a,b,c,e,f=t
    return 15<=a<=25 and (b,c,e,f)==(40-a,a-1,1,1)


def palette(H,J,region):
    # lower neutral, central, boundary, upper neutral
    if region=='A':return [(0,3),(1,4),(0,5),(2,H)]
    return [(4,0),(min(J),1),(max(J)+1,0),(H,2)]


def marks_from_choices(choices,v=497,p=2,q=139):
    data=case(v,p,q);marks={}
    assert len(choices)==13
    for comp,choice in zip(components(),choices):
        option=comp['options'][choice];colors=option['colors'];rel=comp['relations']
        P=palette(data['H'],data['J'],option['region'])
        selected={i for i,c in enumerate(colors) if c}
        lower={i for i,j in rel if j in selected and i not in selected}
        for i,event in enumerate(comp['events']):
            index=colors[i] if colors[i] else (0 if i in lower else 3)
            marks[comp['rec'],event]=P[index]
    assert len(marks)==41
    return marks


def actual_history(marks,v=497,p=2,q=139):
    data=case(v,p,q);H=data['H'];intervals={'6':[571,v,p,q]};ordered=[]
    for side in (0,1):
        side_order=[]
        for rec,(u,w) in CANON.items():
            word,rel,words=event_poset(u,w);rank={e:k for k,e in enumerate(word)}
            seq=tuple(sorted(word,key=lambda e:(marks[rec,e][side],rank[e])))
            index=words.index(seq)
            if side==0:intervals[str(rec)]=[u,w,index,None]
            else:intervals[str(rec)][3]=index
            side_order.extend((marks[rec,e][side],rec,k,e) for k,e in enumerate(seq))
        ordered.append(sorted(side_order))
    obj=dict(ideal='III',digits={},intervals=intervals)
    for side,name in enumerate(('first','second')):
        word=[]
        for cut in range(H+1):
            word.extend(rec for c,rec,_,_ in ordered[side] if c==cut)
            if cut<H:word.append(6)
        obj[name]=word
    return obj


def verify_marks(marks,t,v=497,p=2,q=139):
    data=case(v,p,q);counts=Counter(marks.values());stats=statistics(data,counts)
    assert tuple(stats[k] for k in ('a','b','c','e','f'))==tuple(t)
    assert qualifies(data,counts)
    for rec,(u,w) in CANON.items():
        word,rel,_=event_poset(u,w)
        assert all(all(marks[rec,word[i]][s]<=marks[rec,word[j]][s] for s in (0,1)) for i,j in rel)
    return stats


def export(path):
    C=components()
    with Path(path).open('w') as f:
        print(len(C),file=f)
        for c in C:
            print(len(c['events']),len(c['options']),file=f)
            for o in c['options']:print(*o['counts'],file=f)
