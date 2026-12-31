"""Verify exact paths, negative cases, complete certificates and all 20 transfers."""
from path_pairs import *
from rebuild import normalized

def compression_check():
    for retained in UNIVERSAL:
        d=case(*retained);H=d['H'];l=min(d['J']);r=max(d['J'])
        def cx(x):return x if x<=2 else 4 if x<l else 5 if x<=r else 6
        def cy(y):return min(y,5)
        xlevels=sorted({x for x,y in d['support']});ylevels=sorted({y for x,y in d['support']})
        assert [cx(x) for x in xlevels]==sorted(cx(x) for x in xlevels)
        assert [cy(y) for y in ylevels]==sorted(cy(y) for y in ylevels)
        for x,y in d['support']:
            compressed=(cx(x),cy(y));assert compressed in SUPPORT
            raw=statistics(d,Counter({(x,y):1}));assert tuple(raw[k] for k in ('a','b','c','e','f'))==unit(compressed)
        for mark in SUPPORT:
            expanded=lift(mark,retained);assert expanded in d['support'] and (cx(expanded[0]),cy(expanded[1]))==mark
        assert len(set(lift(m,retained) for m in SUPPORT))==18
    return 20

def check(progress=False):
    for name,digest in load('data/origin.json')['files'].items():assert sha((ROOT/name).read_bytes())==digest,name
    table,local_count=local_table();stored=load('data/local_pairs.json')
    actual={'support':SUPPORT,'event_order':WORD,'path_orders':ORDERS,'accepted_assignments':local_count,'pairs':[[{'counts':t,'marks':m} for t,m in row] for row in table]}
    assert normalized(actual)==normalized(stored)
    assert set(t for row in table for t,m in row)=={tuple(o['counts']) for o in record_data(3)['options']}
    assert compression_check()==20
    for k,row in enumerate(table):
        i,j=divmod(k,8)
        for t,m in row:
            assert tuple(sum(unit(x)[c] for x in m) for c in range(5))==t
            assert all(m[ORDERS[i][s]][0]<=m[ORDERS[i][s+1]][0] and m[ORDERS[j][s]][1]<=m[ORDERS[j][s+1]][1] for s in range(3))
    rows,expected=enumerate_profiles();cert=read_certificate();assert cert==expected
    assert csv_bytes(rows)==(ROOT/'results/profiles.csv').read_bytes()
    assert certificate_bytes(cert)==(ROOT/'data/path_pair_witnesses.bin').read_bytes()
    hist=Counter(m for t,m in rows);assert hist=={FMASK:558,RMASK:480,FMASK|RMASK:924}
    graph=local_graph();assert normalized(graph)==normalized(load('results/local_graph.json'))
    minimum=Counter();bysize=Counter();by_a={};coverage=[[0]*8 for _ in range(8)]
    for t,mask in rows:
        pairs=[(i,j) for i,j in product(range(8),repeat=2) if mask>>(8*i+j)&1]
        minimum[min(graph['distances'][i][j] for i,j in pairs)]+=1;bysize[len(pairs)]+=1
        category='forward_only' if mask==FMASK else 'reverse_only' if mask==RMASK else 'both'
        by_a.setdefault(t[0],Counter())[category]+=1
        for i,j in pairs:coverage[i][j]+=1
    assert minimum=={3:1962} and bysize=={4:1038,8:924}
    universal_unordered=[(i,j) for i in range(8) for j in range(i+1,8) if all(mask&(1<<(8*i+j)|1<<(8*j+i)) for t,mask in rows)]
    assert universal_unordered==[(0,3),(0,4),(1,3),(1,4)]
    assert max(max(row) for row in coverage)==1482<1962
    menus=[]
    for F in FORWARD:
        for R in REVERSE:
            counts=Counter(min(graph['distances'][i][j] for i,j in [F,R] if m>>(8*i+j)&1) for t,m in rows)
            menus.append(dict(forward=F,reverse=R,distance_counts=dict(counts)))
    assert len(menus)==16
    calls=0
    for retained in UNIVERSAL:
        for t,paircode,w in cert:
            pair=divmod(paircode,8);obj=build_history(t,pair,w,retained)
            answer=classify(obj);assert answer['universal'] and answer['pair']==list(retained)
            assert tuple(answer['statistics'][k] for k in ('a','b','c','e','f'))==t
            assert obj['intervals']['3'][2:]==list(pair)
            assert all(x[2:]==[0,0] for rec,x in obj['intervals'].items() if rec not in ('3','6'))
            calls+=1
        if progress:print('PASS retained pair',*retained,'11544 actual history inputs',flush=True)
    assert calls==230880
    statuses=[((15,9,14,0,1),(0,3),'realized'),((15,9,14,0,1),(3,0),'unavailable_record_path_pair'),((14,26,14,1,0),(0,3),'unavailable_record_path_pair'),((14,26,14,1,0),None,'realized'),((14,22,14,5,0),(0,4),'realized'),((20,21,20,0,0),None,'matching_profile'),((20,20,19,1,1),None,'not_realizable'),((0,0,0,0,0),None,'outside_inequality_domain'),((-1,0,0,0,0),None,'outside_inequality_domain'),((14,22,14,5,0),(0,8),'outside_record_path_domain')]
    for t,pair,status in statuses:assert realize(t,pair)['status']==status
    assert realize((14,22,14,5,0),retained=(497,0,1))['status']=='outside_retained_pair_domain'
    assert realize((14,22,14,5))['status']=='invalid_profile'
    result=dict(profiles=1962,forward_only=558,reverse_only=480,both=924,forward_available=1482,reverse_available=1404,
                direction_masks={'forward':FMASK,'reverse':RMASK,'both':FMASK|RMASK},local_support_points=18,raw_compressed_assignments=18**4,
                order_preserving_compressed_assignments=local_count,local_contribution_vectors=76,local_pair_contribution_incidences=sum(map(len,table)),
                ordered_record_path_pairs_tested=64,global_pair_decisions=1962*64,positive_pair_decisions=len(cert),certificate_bytes=len(certificate_bytes(cert)),
                actual_history_classifier_calls=calls,retained_pairs=20,by_a=by_a,coverage=coverage,minimum_local_distance=dict(minimum),pair_count_distribution=dict(bysize),
                universal_unordered_pairs=universal_unordered,minimum_ordered_menus=menus,independent_scientific_verification=False)
    return result

if __name__=='__main__':
    result=check(True);(ROOT/'results/verification.json').write_text(json.dumps(result,indent=2,sort_keys=True)+'\n');print('PASS v3.33 core checks')
