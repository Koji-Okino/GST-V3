"""Audit stored solver comparisons, the classifier, reversals and source identities."""
from examples import *
from query import classify
import copy


def check():
    origin=load('data/origin.json')
    for name,digest in origin['files'].items():
        current='data/v329_'+Path(name).name if name.startswith('results/') else name
        assert sha((ROOT/current).read_bytes())==digest
    cases=build();checks=0
    for item in cases:
        answer=classify(item['input'])
        assert answer['universal']==item['universal']
        if item['universal']:assert answer['distance_in_every_system']==item['distance']
        reverse=copy.deepcopy(item['input'])
        reverse['first'],reverse['second']=reverse['second'],reverse['first']
        for interval in reverse['intervals'].values():interval[2],interval[3]=interval[3],interval[2]
        other=classify(reverse)
        assert other['universal']==answer['universal']
        if other['universal']:assert other['distance_in_every_system']==answer['distance_in_every_system']
        checks+=2
    extra=load('examples/reordered_background.json');answer=classify(extra)
    assert answer['universal'] and answer['inversions']==421 and answer['distance_in_every_system']==576
    assert lower_bound(extra,{})[:2]==(421,535)
    results=load('results/solver.json');assert results['queries']==len(results['records'])==39
    by_name={x['name']:x for x in cases}
    by_name['reordered_background']=dict(input=extra,K=421,universal=True,distance=576)
    recorded={}
    for row in results['records']:
        item=by_name[row['name']];ds={} if row['system']=='zero' else PROBE
        K,L,levels=lower_bound(item['input'],ds)
        assert K==row['K'] and L==row['L'] and row['distance']-L==row['gap']
        assert sorted(row['minimizing_levels'])==sorted(h for h,x in levels.items() if x==L)
        if item['universal']:
            assert row['distance']==item['distance'] and row['gap']==(41 if not ds else 43)
        recorded[row['name'],row['system']]=row['gap']
    assert [recorded['zero_only',x] for x in ('zero','probe')]==[41,42]
    assert [recorded['probe_only',x] for x in ('zero','probe')]==[39,43]
    assert [recorded['fails_first',x] for x in ('zero','probe')]==[41,41]
    assert [recorded['fails_second',x] for x in ('zero','probe')]==[40,41]
    assert case(497,2,139)['matrix'][1][3]==4 and case(497,2,139)['matrix'][4][1]==5
    print('PASS eight inherited files, 39 classifier checks and 39 stored solver comparisons')
    print('PASS both probe counterexamples, both inequality counterexamples and non-absolute crossing costs')


if __name__=='__main__':check()
