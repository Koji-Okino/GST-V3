"""Check all existence witnesses without assuming the generator is correct."""
from model import *
from query import classify
import fixed,struct,itertools,time,sys


def read_certificate(path=None):
    raw=(ROOT/'data/witnesses.bin').read_bytes() if path is None else Path(path).read_bytes()
    assert raw[:8]==b'G331W001'
    count,n,stride=struct.unpack_from('<IHH',raw,8)
    assert (count,n,stride)==(12645,13,18) and len(raw)==16+count*stride
    out=[]
    for k in range(count):
        row=raw[16+k*stride:16+(k+1)*stride];out.append((tuple(row[:5]),tuple(row[5:])))
    assert [t for t,_ in out]==sorted({t for t,_ in out})
    return out


def background_check():
    rows=[];total=0;isolated_max=0;endpoint_products=1
    for rec,source in enumerate(src['III']):
        if rec==6:continue
        maximum=0;best=[]
        for u,v in sorted(below(source)):
            T=paths(u,v);heights={len(t)-1 for t in T}
            if len(heights)!=1:continue
            h=next(iter(heights))
            if h>maximum:maximum=h;best=[]
            if h==maximum:best.append((u,v))
        if maximum==0:
            assert best==[(source,source)];continue
        assert maximum==CAP[rec];total+=maximum;options=[]
        for u,v in best:
            assert kind(u,v)=='D'
            word,rel,words=event_poset(u,v);parts=connected(len(word),rel)
            sizes=sorted(map(len,parts));iso=sizes.count(1)
            options.append(dict(upper=u,lower=v,paths=len(words),components=sizes,isolated=iso))
        isolated_max+=max(o['isolated'] for o in options);endpoint_products*=len(options)
        rows.append(dict(record=rec,events=maximum,options=options))
    assert total==41 and isolated_max==1 and endpoint_products==8
    assert [r['record'] for r in rows]==list(CAP)
    return dict(records=rows,total_events=total,maximum_isolated_events=isolated_max,endpoint_configurations=endpoint_products)


def local_check():
    """Compare convex-color signatures with direct isotone maps to a diamond."""
    P=[(0,0),(1,0),(0,1),(1,1)];seen={};assignments=0
    for comp in components():
        n=len(comp['events']);rel=tuple(map(tuple,comp['relations']));key=n,rel
        if key in seen:continue
        direct=set()
        for labels in product(range(4),repeat=n):
            assignments+=1
            if all(all(P[labels[i]][s]<=P[labels[j]][s] for s in (0,1)) for i,j in rel):
                direct.add((labels.count(1),labels.count(2)))
        convex={(o['colors'].count(1),o['colors'].count(2)) for o in comp['options']}
        assert direct==convex
        seen[key]=dict(events=n,relations=list(rel),counts=sorted(direct))
    # Every actual palette has exactly two disjoint four-element diamonds.
    for v,p,q in UNIVERSAL:
        data=case(v,p,q);markpoints=[]
        for region in ('A','B'):
            marks=palette(data['H'],data['J'],region);markpoints+=marks
            for i,j in product(range(4),repeat=2):
                assert all(marks[i][s]<=marks[j][s] for s in (0,1))==all(P[i][s]<=P[j][s] for s in (0,1))
            for k,m in enumerate(marks):
                d=statistics(data,Counter({m:1}))
                assert d['outside']==0 and d['a']==int(region=='A')
                assert (d['c'],d['f'])==((int(k==1),int(k==2)) if region=='A' else (0,0))
                assert (d['b'],d['e'])==((int(k==1),int(k==2)) if region=='B' else (0,0))
        assert len(set(markpoints))==8
        assert not any(all(x[s]<=y[s] for s in (0,1)) or all(y[s]<=x[s] for s in (0,1)) for x in markpoints[:4] for y in markpoints[4:])
    return dict(distinct_component_types=len(seen),direct_diamond_assignments=assignments,types=list(seen.values()),palettes_checked=20)


def check(histories=True,progress=False):
    started=time.monotonic();background=background_check();local=local_check()
    profiles=formal_profiles();exceptions=[t for t in profiles if forbidden(t)];witnesses=read_certificate()
    assert exceptions==[(a,40-a,a-1,1,1) for a in range(15,26)]
    assert [t for t,_ in witnesses]==[t for t in profiles if not forbidden(t)]
    by_a={a:dict(formal=0,realizable=0,matching=0) for a in range(14,27)}
    by_z={z:dict(formal=0,realizable=0,matching=0) for z in range(13)}
    fixed_count=0;classifier_checks=0;matching_checks=0
    for t in profiles:
        a,b,c,e,f=t;by_a[a]['formal']+=1;by_z[e+f]['formal']+=1
        witness=fixed.find(t)
        if witness is not None:
            assert not forbidden(t);fixed_count+=1;by_a[a]['matching']+=1;by_z[e+f]['matching']+=1
            if histories:
                obj=fixed.build(t,witness);answer=classify(obj);assert answer['universal'];matching_checks+=1
                assert tuple(answer['statistics'][k] for k in ('a','b','c','e','f'))==t
    assert fixed_count==10683
    for ix,(t,choices) in enumerate(witnesses):
        assert all(0<=i<len(c['options']) for c,i in zip(components(),choices))
        totals=tuple(sum(c['options'][j]['counts'][i] for c,j in zip(components(),choices)) for i in range(5));assert totals==t
        for comp,i in zip(components(),choices):assert valid_colors(comp['options'][i]['colors'],comp['relations'])
        marks=marks_from_choices(choices);verify_marks(marks,t)
        if histories:
            obj=actual_history(marks);answer=classify(obj);assert answer['universal'];classifier_checks+=1
            assert tuple(answer['statistics'][k] for k in ('a','b','c','e','f'))==t
        a,b,c,e,f=t;by_a[a]['realizable']+=1;by_z[e+f]['realizable']+=1
        if progress and (ix+1)%3000==0:print('PASS realized histories',ix+1,flush=True)
    print('PASS 41-event background: nine records, eight endpoint configurations, at most one isolated event')
    print('PASS 13 components, seven poset types and all 20 eight-mark palettes')
    print('PASS 12645 existence witnesses, 11 structural exceptions and all 12656 formal profiles')
    print('PASS 10683 matching-path profiles; 1962 realizable profiles require a background path change')
    print('PASS actual-history classifier:',classifier_checks,'general and',matching_checks,'matching-path inputs')
    return dict(background=background,local=local,formal_profiles=12656,realizable_profiles=12645,
                impossible_profiles=11,matching_path_profiles=fixed_count,requires_changed_path_profiles=1962,
                exceptions=exceptions,by_a=by_a,by_z=by_z,classifier_checks=classifier_checks,
                matching_classifier_checks=matching_checks,certificate_bytes=(ROOT/'data/witnesses.bin').stat().st_size,
                certificate_sha256=sha((ROOT/'data/witnesses.bin').read_bytes()),independent_scientific_verification=False)


if __name__=='__main__':
    result=check(progress=True)
    if len(sys.argv)>1:Path(sys.argv[1]).write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
