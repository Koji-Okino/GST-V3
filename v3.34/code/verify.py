"""Verify all finite coefficient tests, closed predicates and actual histories."""
from pathlib import Path
from collections import Counter
import csv, hashlib, io, json, struct
import criterion as C
import construct as K
import path_pairs as P

ROOT = Path(__file__).resolve().parents[1]


def encoded(x):
    return (json.dumps(x, indent=2, sort_keys=True)+'\n').encode()


def coefficient_bytes():
    lines = ['height,C,F,B,E,multiplicity']
    for engine in C.engines():
        for q, count in sorted(engine.coefficients.items(), key=lambda x: (x[0][0]+x[0][1],x[0][0],x[0][2])):
            lines.append(','.join(map(str, (engine.total, *q, count))))
    return ('\n'.join(lines)+'\n').encode()


def local_bytes():
    return ('direction,a,b,c,e,f\n'+''.join(','.join(map(str,(d,*q)))+'\n'
            for d, direction in enumerate(('forward','reverse')) for q in C.mixed_local(direction))).encode()


def certificate_bytes(rows):
    result = bytearray(b'G334D001'+struct.pack('<IHH',len(rows),2,14))
    for t, paircode, w in rows:
        result.extend(bytes([*t,paircode])+struct.pack('<4H',*w))
    return bytes(result)


def parse_certificate(raw):
    assert raw[:8] == b'G334D001'
    assert struct.unpack_from('<IHH',raw,8) == (2886,2,14)
    assert len(raw) == 40420
    rows=[]
    for start in range(16,len(raw),14):
        r=raw[start:start+14];t=tuple(r[:5]);paircode=r[5];w=struct.unpack('<4H',r[6:])
        assert paircode in (3,24)
        rows.append((t,paircode,w))
    keys=[(t,paircode) for t,paircode,w in rows]
    assert keys == sorted(set(keys))
    return rows


def verify_history(obj,t,pair,retained):
    answer=P.classify(obj)
    assert answer['universal'] and answer['pair'] == list(retained)
    assert tuple(answer['statistics'][k] for k in ('a','b','c','e','f')) == t
    assert obj['intervals']['3'][2:] == list(pair)
    assert all(value[2:]==[0,0] for rec,value in obj['intervals'].items() if rec not in ('3','6'))


def outputs(progress=True):
    origin=json.loads((ROOT/'data/origin.json').read_text())
    for name,row in origin['files'].items():
        assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==row['sha256'],name
    assert tuple(P.RECORDS)==C.RECORDS and tuple(P.CAP.values())==C.HEIGHTS
    assert C.REST_HEIGHTS==(4,7,4,2,9,2,7,2)
    T=C.domain();assert len(T)==12656 and T==tuple(P.formal_profiles())
    table=P.local_table()[0]
    for direction,pair in [('forward',(0,3)),('reverse',(3,0))]:
        row=table[8*pair[0]+pair[1]]
        exact=tuple(t for t,marks in row if not P.zero_cost(t,4))
        assert exact==C.mixed_local(direction) and len(row)==45
    states=Counter();by_a={};counts_lines=['a,b,c,e,f,matching,forward,reverse']
    class_lines=['a,b,c,e,f,minimum_changes,direction,ordered_pair_mask']
    cert=[];allcounts={};groups=Counter();boundary=Counter();maximum=[0,0,0]
    source32=list(csv.DictReader((ROOT/'data/v332_profiles.csv').open()))
    source33={tuple(int(r[k]) for k in ('a','b','c','e','f')):int(r['ordered_pair_mask'])
              for r in csv.DictReader((ROOT/'data/v333_profiles.csv').open())}
    for t,previous in zip(T,source32):
        result=C.closed(t);m,fwd,rev=C.exact_counts(t);allcounts[t]=(m,fwd,rev)
        expected='matching' if m else 'one_change' if fwd or rev else 'impossible'
        assert result['status']==expected,(t,result,m,fwd,rev)
        assert result['minimum_changes']==int(previous['min_changes'])
        assert tuple(int(previous[k]) for k in ('a','b','c','e','f'))==t
        states[result['status']]+=1
        a,b,c,e,f=t;A=c+f==a and f in C.ODD_HOLES;B=b+e==41-a and e in C.ODD_HOLES
        groups['A']+=A;groups['B']+=B;groups['intersection']+=A and B
        if A:boundary['A'+str(f)]+=1
        if B:boundary['B'+str(e)]+=1
        for k,n in enumerate((m,fwd,rev)):maximum[k]=max(maximum[k],n)
        counts_lines.append(','.join(map(str,(*t,m,fwd,rev))))
        class_lines.append(','.join(map(str,(*t,result['minimum_changes'],result['direction'],result['pair_mask']))))
        if expected=='one_change':
            direction='both' if fwd and rev else 'forward_only' if fwd else 'reverse_only'
            assert result['direction']==direction and result['pair_mask']==source33[t]
            by_a.setdefault(a,Counter())[direction]+=1
            for name,count,code in [('forward',fwd,3),('reverse',rev,24)]:
                if count:
                    w=K.witness(t,name);assert w is not None;cert.append((t,code,w))
    assert len(source32)==12656 and len(source33)==1962
    assert states=={'matching':10683,'one_change':1962,'impossible':11}
    assert groups=={'A':1102,'B':933,'intersection':63}
    assert boundary=={'A1':567,'A3':345,'A5':190,'B1':489,'B3':290,'B5':154}
    cert.sort();raw=certificate_bytes(cert);assert parse_certificate(raw)==cert
    assert len(cert)==2886 and len(raw)==40420
    fresh_masks,_=P.enumerate_profiles()
    assert all(C.closed(t)['pair_mask']==mask for t,mask in fresh_masks) and len(fresh_masks)==1962
    if progress:print('PASS 12656 coefficient tests, all closed predicates, and 125568 inherited pair tests',flush=True)
    for a in range(14,27):
        fwd,rev=C.forced_counts(a)
        assert fwd==by_a[a].get('forward_only',0) and rev==by_a[a].get('reverse_only',0)
    assert sum(C.G(m) for m in range(12))==567 and sum(C.H(m) for m in range(12))==489
    assert 567-11+2==558 and 489-11+2==480 and 558-480==sum(range(1,13))==78
    regularF=[t for t in T if C.closed(t)['status']=='one_change' and t[2]==t[0]-1 and t[4]==1]
    regularR=[t for t in T if C.closed(t)['status']=='one_change' and t[1]==40-t[0] and t[3]==1]
    assert len(regularF)==556 and len(regularR)==478
    outside=[t for t in T if C.closed(t)['status']=='one_change' and not ((t[2]+t[4]==t[0] and t[4] in C.ODD_HOLES) or (t[1]+t[3]==41-t[0] and t[3] in C.ODD_HOLES))]
    assert outside==[C.EXTRA]
    # The two capacity examples printed in the manuscript use these groups.
    for direction,u,bins in [
        ('forward',(4,0,3,0,1),((9,2),(4,2),(7,7),(4,2))),
        ('reverse',(4,0,1,0,3),((9,4),(4,),(7,7),(2,2,2)))]:
        assert u in C.mixed_local(direction)
        assert Counter(x for group in bins for x in group)==Counter(C.REST_HEIGHTS)
        ccap,fcap,bcap,ecap=map(sum,bins)
        a,b,c,e,f=(x-y for x,y in zip(C.EXTRA,u))
        assert ccap+fcap==a and (ccap,fcap,bcap)==(c,f,b) and ecap==e+1
    calls=0
    for retained in P.UNIVERSAL:
        for t,code,w in cert:
            direction='forward' if code==3 else 'reverse';pair=divmod(code,8)
            obj=K.history(t,direction,retained,w)
            verify_history(obj,t,pair,retained);calls+=1
        if progress:print('PASS retained pair',*retained,'2886 direction witnesses',flush=True)
    assert calls==57720
    matching_calls=0
    for t in T:
        if C.closed(t)['status']=='matching':
            obj=K.matching_history(t);verify_history(obj,t,(0,0),(497,2,139));matching_calls+=1
    assert matching_calls==10683
    examples=K.examples();assert len(examples)==37
    assert C.closed((20,20,19,1,1))['status']=='impossible'
    assert C.closed((0,0,0,0,0))['status']=='outside_domain'
    assert C.closed((1,2,3,4))['status']=='outside_domain'
    assert K.realize(C.EXTRA,retained=(497,0,1))['status']=='outside_retained_pair_domain'
    for t in C.FORWARD_EXCEPTIONS:assert K.realize(t,'reverse')['status']=='unavailable_direction'
    for t in C.REVERSE_EXCEPTIONS:assert K.realize(t,'forward')['status']=='unavailable_direction'
    result=dict(version='v3.34 final',formal_profiles=12656,matching_profiles=10683,
                one_change_profiles=1962,impossible_profiles=11,forward_only=558,reverse_only=480,both=924,
                regular_forward_only=556,regular_reverse_only=478,direction_exceptions=4,
                membership_exception=C.EXTRA,by_a=by_a,boundary_groups=boundary,boundary_union=1972,
                boundary_intersection=63,coefficient_support_sizes=[len(e.coefficients) for e in C.engines()],
                labeled_capacity_assignments=[4**9,4**8],local_mixed_contributions=[27,27],
                maximum_allocation_certificate_counts=maximum,fixed_direction_positive_decisions=2886,
                fixed_direction_decisions=3924,inherited_ordered_pair_decisions=125568,
                certificate_bytes=len(raw),changed_history_calls=calls,matching_history_calls=matching_calls,
                total_history_calls=calls+matching_calls,stored_examples=len(examples),
                external_scientific_replication=False)
    data={'results/verification.json':encoded(result),'results/counts.csv':('\n'.join(counts_lines)+'\n').encode(),
          'results/classification.csv':('\n'.join(class_lines)+'\n').encode(),
          'results/coefficients.csv':coefficient_bytes(),'results/local_contributions.csv':local_bytes(),
          'data/direction_witnesses.bin':raw,'examples/histories.json':encoded(examples)}
    return result,data


if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__);parser.add_argument('--write',action='store_true');args=parser.parse_args()
    result,data=outputs()
    for name,raw in data.items():
        if args.write:(ROOT/name).write_bytes(raw)
        else:assert (ROOT/name).read_bytes()==raw,name
    print('PASS complete v3.34 verification')
