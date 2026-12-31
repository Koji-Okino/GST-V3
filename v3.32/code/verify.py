"""Verify exact single-change locations, certificates and actual histories."""
from records import *
from query import classify
import csv,io,struct,itertools

def normalized(x):return json.dumps(json.loads(json.dumps(x)),sort_keys=True)

def direct_local_check():
    # A separate exhaustive isotone-map calculation, not convex color enumeration.
    P=[(0,0),(1,0),(0,1),(1,1)];seen={};tried=0
    for rec in RECORDS:
        lowers=[CANON[rec][1]]+({3:[260],17:[73],18:[282]}.get(rec,[]))
        for lower in lowers:
            for comp in record_data(rec,lower)['components']:
                rel=tuple(map(tuple,comp['relations']));n=len(comp['events']);key=(n,rel)
                if key in seen:continue
                counts=set()
                for labels in product(range(4),repeat=n):
                    tried+=1
                    if all(all(P[labels[i]][s]<=P[labels[j]][s] for s in (0,1)) for i,j in rel):counts.add((labels.count(1),labels.count(2)))
                calculated={(o['colors'].count(1),o['colors'].count(2)) for o in comp['options']}
                assert counts==calculated
                seen[key]=sorted(counts)
    palettes=0
    for pair in UNIVERSAL:
        d=case(*pair);marks=[]
        for region in ('A','B'):
            p=palette(d['H'],d['J'],region);marks+=p
            for i,j in product(range(4),repeat=2):assert all(p[i][s]<=p[j][s] for s in (0,1))==all(P[i][s]<=P[j][s] for s in (0,1))
            for k,m in enumerate(p):
                t=statistics(d,Counter({m:1}))
                assert t['outside']==0 and t['a']==int(region=='A')
                assert tuple(t[x] for x in ('b','c','e','f'))==((0,int(k==1),0,int(k==2)) if region=='A' else (int(k==1),0,int(k==2),0))
        assert all(not(all(x[s]<=y[s] for s in (0,1)) or all(y[s]<=x[s] for s in (0,1))) for x in marks[:4] for y in marks[4:])
        palettes+=1
    return dict(component_types=len(seen),direct_diamond_assignments=tried,palettes=palettes)

def minimum_certificate():
    raw=(ROOT/'data/minimum_witnesses.bin').read_bytes()
    assert raw[:8]==b'G332W001';assert struct.unpack_from('<IHH',raw,8)==(12645,9,23)
    assert len(raw)==16+12645*23
    out=[]
    for k in range(12645):
        row=raw[16+k*23:16+(k+1)*23];t=tuple(row[:5]);choices=struct.unpack('<9H',row[5:]);out.append((t,choices))
    assert [t for t,_ in out]==sorted(set(t for t,_ in out))
    return out

def location_certificate(path=None):
    raw=(ROOT/'data/location_witnesses.bin').read_bytes() if path is None else Path(path).read_bytes()
    assert raw[:8]==b'G332L001';assert struct.unpack_from('<IHH',raw,8)==(3500,9,14)
    assert len(raw)==16+3500*14
    out=[]
    for k in range(3500):
        row=raw[16+k*14:16+(k+1)*14]
        out.append((tuple(row[:5]),row[5],struct.unpack('<4H',row[6:])))
    keys=[(t,r) for t,r,_ in out];assert keys==sorted(set(keys))
    return out

def check(progress=False):
    background=background_check();direct=direct_local_check();profiles=formal_profiles()
    data=list(csv.DictReader(io.StringIO((ROOT/'results/profiles.csv').read_text())))
    assert [tuple(int(r[k]) for k in ('a','b','c','e','f')) for r in data]==profiles
    expected={tuple(int(r[k]) for k in ('a','b','c','e','f')):(int(r['min_changes']),int(r['one_change_mask'])) for r in data}
    prior=list(csv.DictReader(io.StringIO((ROOT/'data/v331_profiles.csv').read_text())))
    assert [tuple(int(r[k]) for k in ('a','b','c','e','f')) for r in prior]==profiles
    for t,r in zip(profiles,prior):
        best,mask=expected[t];zero=matching_residual(FULL,t)
        assert (zero is not None)==bool(int(r['matching_paths']))==(best==0)
        assert bool(int(r['realizable']))==(not forbidden(t))==(best>=0)
    positive=minimum_certificate();assert [t for t,_ in positive]==[t for t in profiles if not forbidden(t)]
    for t,choices in positive:
        opts=[]
        for rec,i in zip(RECORDS,choices):
            options=record_data(rec)['options'];assert 0<=i<len(options);opts.append(options[i])
        assert tuple(sum(o['counts'][j] for o in opts) for j in range(5))==t
        assert sum(o['cost'] for o in opts)==expected[t][0]
    loc=location_certificate();required=[];masks=Counter();by_a={a:Counter() for a in range(14,27)}
    calls=0;queries=0;alternate=0
    for t in profiles:
        best,_=expected[t];a=t[0];by_a[a]['formal']+=1
        if best==-1:
            assert forbidden(t);by_a[a]['impossible']+=1;continue
        if best==0:
            obj=construct(t);answer=classify(obj);assert answer['universal'];calls+=1
            assert tuple(answer['statistics'][k] for k in ('a','b','c','e','f'))==t
            by_a[a]['matching']+=1;continue
        assert best==1;bits=0
        for i,rec in enumerate(RECORDS):
            w=single_change(t,rec);queries+=1
            if w is not None:bits|=1<<i;required.append((t,rec,w))
        assert bits==expected[t][1] and bits in (2,6,166)
        assert bits&2
        assert single_change(t,3,260) is None;alternate+=1
        masks[bits]+=1;by_a[a][str(bits)]+=1;by_a[a]['one_change']+=1
    assert loc==required
    for index,(t,rec,w) in enumerate(loc):
        j,A,AC,BC=w;remaining=FULL^(1<<RECORDS.index(rec))
        assert A&remaining==A and AC&A==AC and BC&(remaining^A)==BC
        options=record_data(rec)['options'];assert j<len(options) and options[j]['cost']==1
        residual=tuple(a-b for a,b in zip(t,options[j]['counts']));assert min(residual)>=0
        a,b,c,e,f=residual;N=SUMS[remaining]
        assert SUMS[A]==a and c<=SUMS[AC]<=a-f and b<=SUMS[BC]<=N-a-e
        obj=construct(t,rec,w);answer=classify(obj);calls+=1
        assert answer['universal'] and tuple(answer['statistics'][k] for k in ('a','b','c','e','f'))==t
        if progress and (index+1)%1000==0:print('PASS actual single-change histories',index+1,flush=True)
    assert masks=={2:1054,6:593,166:315} and calls==14183 and queries==17658 and alternate==1962
    result=dict(background=background,local_check=direct,formal_profiles=12656,zero_changes=10683,one_change=1962,impossible=11,
        location_classes=[dict(records=[RECORDS[i] for i in range(9) if mask>>i&1],profiles=masks[mask]) for mask in sorted(masks)],
        record_counts={str(r):sum(n for m,n in masks.items() if m>>i&1) for i,r in enumerate(RECORDS)},
        by_a=by_a,location_tests=queries,alternate_record3_endpoint_tests=alternate,actual_history_classifier_calls=calls,
        location_certificate_bytes=16+3500*14,minimum_certificate_bytes=16+12645*23,
        independent_scientific_verification=False)
    print('PASS all eight backgrounds; every local option is dominated by the canonical choice')
    print('PASS 12656 profiles: 10683 zero changes, 1962 one change, 11 impossible')
    print('PASS 17658 location tests: classes 1054 / 593 / 315; record 3 works for all 1962')
    print('PASS all 1962 alternate-endpoint exclusions for record 3')
    print('PASS 3500 location witnesses and 14183 actual-history classifier calls')
    return result

if __name__=='__main__':
    result=check(progress=True)
    if len(__import__('sys').argv)>1:Path(__import__('sys').argv[1]).write_text(json.dumps(result,indent=2,sort_keys=True)+'\n')
