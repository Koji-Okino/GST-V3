"""Verify the restricted-cost classification, witnesses and actual histories."""
from pathlib import Path
from collections import Counter
import hashlib,json,struct
import restricted as X
import criterion as C
import records as R
import optimal as O
import path_pairs as P
from v335_verify import endpoint_checks

ROOT=X.ROOT
def encoded(x):return (json.dumps(x,indent=2,sort_keys=True)+'\n').encode()

def matching_complement(T):
    """Test Theorem 1's last row independently of its ordered decision code."""
    assert tuple(R.CAP.values()) == C.HEIGHTS
    capacities = C.Capacities(C.HEIGHTS)
    classes = Counter()
    for t in T:
        a,b,c,e,f = t
        ak = f if c+f == a else None
        bk = e if b+e == 41-a else None
        if 1 in (ak,bk):
            group = 'unit'
        elif ak == bk == 3:
            group = 'double_three'
        elif ak in (3,5) or bk in (3,5):
            group = 'other_three_or_five'
        elif t == X.SPECIAL:
            group = 'special'
        else:
            group = 'complement'
        classes[group] += 1
        matches = (group == 'complement')
        assert matches == (capacities.count(t) > 0), t
        assert matches == (R.matching_residual(R.FULL,t) is not None), t
        assert matches == (C.closed(t)['status'] == 'matching'), t
        assert matches == (X.decide(t)['minimum_local_rewrites'] == 0), t
    assert classes == dict(unit=1045, double_three=7, other_three_or_five=920,
                           special=1, complement=10683)
    assert sum(classes.values()) == len(T) == 12656
    return dict(classes)

def proof_outputs():
    origin=json.loads((ROOT/'data/origin_v335.json').read_text())
    for name,item in origin['files'].items():assert hashlib.sha256((ROOT/name).read_bytes()).hexdigest()==item['sha256'],name
    graphs,spec,local=endpoint_checks();assert spec==(ROOT/'data/posets.txt').read_bytes()
    assert R.event_poset(428,72)[1]==R.event_poset(428,73)[1]
    zero=lambda v:{tuple(o['counts']) for o in R.record_data(3,v)['options'] if O.weight(o['counts'],4)==0}
    assert zero(247)==zero(260) and len(zero(247))==18
    blocks=[]
    for r in R.RECORDS:
        word,rel,_=R.event_poset(*R.CANON[r])
        sizes=[len(word)] if r==3 else [len(c) for c in R.connected(len(word),rel)]
        blocks.append((r,sizes))
    assert Counter(n for r,s in blocks for n in s)=={2:4,3:1,4:5,5:2}
    T=C.domain();partition=matching_complement(T);classification=['a,b,c,e,f,minimum_local_rewrites,optimal_support_family_mask']
    counts=Counter();families=Counter();old_counts=Counter();certificate=[];thirteen=[];unit=[];double_three=[]
    for t in T:
        d=X.decide(t);value=-1 if d['minimum_local_rewrites'] is None else d['minimum_local_rewrites'];family=X.family_mask(t)
        counts[value]+=1;families[(value,family)]+=1
        if C.closed(t)['status']=='one_change':old_counts[value]+=1
        assert (value==0)==(C.closed(t)['status']=='matching')
        a,b,c,e,f=t
        if (c+f==a and f==1) or (b+e==41-a and e==1):unit.append(t)
        if c+f==a and f==3 and b+e==41-a and e==3:double_three.append(t)
        classification.append(','.join(map(str,(*t,value,family))))
        if value>0:
            for S in d['optimal_changed_sets']:
                code=int(7 in S)+2*int(17 in S);w=X.witness(t,code);assert w is not None
                certificate.append((t,code,w))
        if value==22:
            thirteen.append(t)
            assert all(R.single_change(t,r) is None for r in R.RECORDS if r!=3)
    assert counts=={0:10683,5:1,10:314,12:593,22:13,-1:1052}
    assert families=={(0,1):10683,(5,6):1,(10,4):314,(12,2):593,(22,8):13,(-1,0):1052}
    assert old_counts=={5:1,10:314,12:593,22:13,-1:1041}
    assert len(unit)==1045 and len(double_three)==7 and not set(unit)&set(double_three)
    assert double_three==[(a,38-a,a-3,3,3) for a in range(17,24)]
    explicit=sorted((a,41-a-e,a-f,e,f) for e,f,lo,hi in [(5,3,17,21),(3,5,19,23),(5,5,19,21)] for a in range(lo,hi+1))
    assert thirteen==explicit and len(certificate)==922
    keys=[(t,s) for t,s,w in certificate];assert keys==sorted(set(keys))
    raw=bytearray(b'G336W001'+struct.pack('<IHH',len(certificate),3,16))
    for t,s,w in certificate:raw.extend(bytes([*t,s])+struct.pack('<5H',*w))
    assert len(raw)==14768
    decoded=[(tuple(raw[i:i+5]),raw[i+5],struct.unpack('<5H',raw[i+6:i+16])) for i in range(16,len(raw),16)]
    assert decoded==certificate
    special=X.special_scenarios();assert len(special)==145 and sum(x[2] for x in special)==1807
    assert [(S,W,k,c) for S,W,k,c in special if c]==[((7,),(5,),4,12),((17,),(5,),4,12)]
    sc=['id,records,costs,kernels,count']
    for i,(S,W,k,c) in enumerate(special):sc.append(','.join(map(str,(i,';'.join(map(str,S)),';'.join(map(str,W)),k,c))))
    summary=dict(version='v3.36',matching_partition=partition,formal_profiles=12656,feasible_profiles=11604,
                 matching_profiles=10683,positive_cost_profiles=921,impossible_profiles=1052,
                 newly_impossible_among_previous_nonmatching=1041,unit_boundary_obstructions=1045,double_three_obstructions=7,
                 cost_counts={str(k):v for k,v in sorted(counts.items())},minimum_two_change_profiles=13,
                 profile_support_witnesses=922,certificate_bytes=14768,retained_pairs=20,endpoint_configurations=8,
                 expected_optimal_history_calls=147520,expected_matching_history_calls=10683,expected_total_history_calls=158203,
                 special_scenarios=145,special_kernels=1807,special_positive_scenarios=2,inherited_files=len(origin['files']))
    examples=X.examples();assert len(examples)==16
    data={'results/classification.csv':('\n'.join(classification)+'\n').encode(),
          'results/local_options.csv':local,'results/local_graphs.json':encoded(graphs),
          'results/special_scenarios.csv':('\n'.join(sc)+'\n').encode(),
          'results/classification_summary.json':encoded(summary),
          'results/effective_blocks.json':encoded([dict(record=r,sizes=s) for r,s in blocks]),
          'results/thirteen_profiles.csv':('a,b,c,e,f\n'+'\n'.join(','.join(map(str,t)) for t in thirteen)+'\n').encode(),
          'data/restricted_witnesses.bin':bytes(raw),'examples/histories.json':encoded(examples)}
    return summary,data,certificate

def verify_histories(certificate):
    calls=0
    for retained in P.UNIVERSAL:
        for endpoints in X.ENDPOINTS:
            for t,s,w in certificate:
                obj=X.history(t,s,retained,endpoints,saved=w);answer=P.classify(obj)
                assert answer['universal'] and answer['pair']==list(retained)
                assert tuple(answer['statistics'][k] for k in ('a','b','c','e','f'))==t
                assert O.local_cost(obj)==(X.decide(t)['minimum_local_rewrites'],list(X.SUPPORTS[s]))
                assert obj['intervals']['3'][2]==obj['intervals']['3'][3]
                calls+=1
        print('PASS retained pair',*retained,'7376 restricted optimal histories on eight endpoint configurations',flush=True)
    assert calls==147520;matching=0
    for t in C.domain():
        if X.decide(t)['minimum_local_rewrites']!=0:continue
        obj=X.history(t);answer=P.classify(obj)
        assert answer['universal'] and O.local_cost(obj)==(0,[])
        assert tuple(answer['statistics'][k] for k in ('a','b','c','e','f'))==t
        matching+=1
    assert matching==10683
    return dict(optimal_history_calls=calls,matching_history_calls=matching,total_history_calls=calls+matching,stored_examples=16)

if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--write',action='store_true');p.add_argument('--proof-only',action='store_true');a=p.parse_args()
    summary,data,cert=proof_outputs()
    for name,raw in data.items():
        if a.write:(ROOT/name).write_bytes(raw)
        else:assert (ROOT/name).read_bytes()==raw,name
    if not a.proof_only:print(json.dumps(verify_histories(cert),indent=2,sort_keys=True))
    print('PASS restricted proof tables and certificates',flush=True)
