"""Realizable examples, sharp count bounds and the two individual probe failures."""
from graphs import *
import sys

CAP={2:4,3:4,7:7,12:4,14:2,15:9,16:2,17:7,18:2}
BG={i:next(pair for pair in sorted(below(src['III'][i]))
           if kind(*pair)=='D' and len(paths(*pair)[0])==n+1)
    for i,n in CAP.items()}


def realize(v,p,q,assignment):
    T=paths(571,v);H=len(T[p])-1
    assert len(T[q])==H+1 and set(assignment)==set(CAP)
    events=[];marks=Counter()
    for rec in CAP:
        a=assignment[rec]
        assert len(a)==CAP[rec]
        assert all(0<=i<=H and 0<=j<=H for i,j in a)
        assert all(i<=u and j<=w for (i,j),(u,w) in zip(a,a[1:]))
        for step,mark in enumerate(a):events.append((rec,step,mark));marks[mark]+=1
    intervals={'6':[571,v,p,q]}
    intervals.update({str(k):[u,w,0,0] for k,(u,w) in BG.items()})
    obj=dict(ideal='III',digits={},intervals=intervals)
    orders=[]
    for side,name in enumerate(('first','second')):
        word=[];order=[]
        for cut in range(H+1):
            for rec,step,mark in sorted(events):
                if mark[side]==cut:word.append(rec);order.append((rec,step))
            if cut<H:word.append(6)
        obj[name]=word;orders.append(order)
    rank={x:i for i,x in enumerate(orders[1])}
    K=sum(rank[x]>rank[y] for x,y in combinations(orders[0],2))
    assert len(orders[0])==len(orders[1])==41
    return obj,marks,K


def build():
    cases={}
    for z in range(13):
        # A occupies 26 events on five complete records, B the remaining 15 events.
        assignment={}
        outer=(2,3,12)[:(z+3)//4]
        remaining=z
        for rec in outer:
            take=min(4,remaining);remaining-=take
            assignment[rec]=[(0,4)]*(4-take)+[(0,5)]*take
        assert remaining==0
        core=8+(z+1)//2
        for rec in (2,3,7,12,17):
            if rec in outer:continue
            take=min(CAP[rec],core);core-=take
            assignment[rec]=[(1,3)]*(CAP[rec]-take)+[(1,4)]*take
        assert core==0
        for rec in (14,15,16,18):
            neutral=int(rec==15)
            assignment[rec]=[(4,1)]*neutral+[(5,1)]*(CAP[rec]-neutral)
        cases[f'tradeoff_{z:02}']=(497,2,139,assignment)
    cases['balanced']=(497,2,139,{rec:[(1,4) if rec in (2,7,15) else (5,1)]*n for rec,n in CAP.items()})
    cases['lower_split']=(497,2,139,{rec:[(1,4) if rec in (7,17) else (5,1)]*n for rec,n in CAP.items()})
    for name,which in [('fails_first',0),('fails_second',1)]:
        assignment={rec:[(1,4) if rec in (2,7,15) else (5,1)]*n for rec,n in CAP.items()}
        assignment[15]=[(1,3)]*9
        for rec in (12,14,16,18):assignment[rec]=[(4,1)]*CAP[rec]
        if which==0:assignment[3]=[(4,1)]+[(5,1)]*3
        else:assignment[2]=[(1,3)]+[(1,4)]*3
        cases[name]=(497,2,139,assignment)
    cases['zero_only']=(530,2,37,{rec:[(1,4) if rec in (2,7,15) else (4,1)]*n for rec,n in CAP.items()})
    cases['probe_only']=(497,2,138,{rec:[(1,4) if rec in (2,7,15) else (5,1)]*n for rec,n in CAP.items()})
    out=[]
    for name,(v,p,q,assignment) in sorted(cases.items()):
        obj,marks,K=realize(v,p,q,assignment)
        item=dict(name=name,input=obj,marks=[[*mark,n] for mark,n in sorted(marks.items())],K=K)
        if (v,p,q) in UNIVERSAL:
            c=case(v,p,q);stats=statistics(c,marks);yes=qualifies(c,marks)
            item.update(statistics=stats,universal=yes)
            if yes:item['distance']=K+c['t']+sum(n*c['matrix'][i][j] for (i,j),n in marks.items())
            if name.startswith('tradeoff'):
                z=int(name[-2:])
                assert yes and stats['e']==0 and stats['f']==z
                assert stats['a']==26 and stats['b']==14 and stats['c']==8+(z+1)//2
                assert 41-stats['b']-stats['c']==19-(z+1)//2
            elif name=='balanced':assert yes and item['distance']==575
            elif name=='lower_split':assert yes and stats['a']==14
            else:
                assert not yes and min(stats['first_slack'],stats['second_slack'])==-2
                assert max(stats['first_slack'],stats['second_slack'])==0
        else:item['universal']=False
        out.append(item)
    assert len(out)==19 and sum(x['universal'] for x in out)==15
    return out


def lower_bound(obj,digits):
    u,v,p,q=obj['intervals']['6'];T=paths(u,v);E=edits(T,book(digits))
    G=[[] for t in T]
    for x,y in E:G[x].append(y)
    D={(p,len(T[p])-1):0};queue=list(D)
    for x,h in queue:
        for y in G[x]:
            state=y,min(h,len(T[y])-1)
            if state not in D:D[state]=D[x,h]+1;queue.append(state)
    event_words={}
    for rec,value in obj['intervals'].items():
        if rec=='6':continue
        a,b,first,last=value;S=paths(a,b);labeling=code(a,b)
        if labeling is not None:
            event_words[int(rec)]=[[(int(rec),next(iter(labeling[y]-labeling[x])))
                                   for x,y in zip(S[k],S[k][1:])] for k in (first,last)]
        else:
            assert first==last
            event_words[int(rec)]=[[(int(rec),j) for j in range(len(S[first])-1)]]*2
    cutmaps=[];orders=[]
    for side,name in enumerate(('first','second')):
        count=Counter();cut=0;marks={};order=[]
        for rec in obj[name]:
            if rec==6:cut+=1
            else:
                event=event_words[rec][side][count[rec]];count[rec]+=1;marks[event]=cut;order.append(event)
        cutmaps.append(marks);orders.append(order)
    counts=Counter((cutmaps[0][event],cutmaps[1][event]) for event in cutmaps[0])
    rank={x:i for i,x in enumerate(orders[1])}
    K=sum(rank[x]>rank[y] for x,y in combinations(orders[0],2))
    R=floors(T)
    levels={h:K+d+sum(n*R[h][T[p][i]][T[q][j]] for (i,j),n in counts.items())
            for (x,h),d in D.items() if x==q}
    return K,min(levels.values()),levels


def check():
    expected=load('examples/histories.json');actual=build()
    assert actual==expected
    # Integer consequences of the two inequalities; classify all five-count tuples.
    checked=accepted=0;max_outer=max_noncore=0;seen=set()
    for a in range(42):
        B=41-a
        for c in range(a+1):
            for f in range(a-c+1):
                for b in range(B+1):
                    for e in range(B-b+1):
                        checked+=1
                        if 2*b<a+e+2 or 2*c<B+f+1:continue
                        accepted+=1;z=e+f;noncore=41-b-c
                        assert 14<=a<=26 and z<=12 and noncore<=19-(z+1)//2
                        max_outer=max(max_outer,z);max_noncore=max(max_noncore,noncore);seen.add(z)
    assert seen==set(range(13)) and (max_outer,max_noncore)==(12,19)
    result=dict(examples=19,universal_examples=15,tradeoff_examples=13,
                aggregate_tuples_checked=checked,aggregate_tuples_accepted=accepted,
                maximum_outer=12,maximum_noncore=19)
    print('PASS 19 realizable histories, all 13 sharp tradeoff examples')
    print('PASS',checked,'aggregate count tuples,',accepted,'satisfy both inequalities')
    return result


if __name__=='__main__':
    if len(sys.argv)>1 and sys.argv[1]=='build':
        (ROOT/'examples/histories.json').write_text(json.dumps(build(),indent=1,sort_keys=True)+'\n')
    else:
        result=check()
        if len(sys.argv)>1:Path(sys.argv[1]).write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
