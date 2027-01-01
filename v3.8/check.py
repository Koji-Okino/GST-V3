"""Author-side checks of GST v3.8; exact default results.json comparison."""
import os
import resource
resource.setrlimit(resource.RLIMIT_AS,(27_500_000_000,27_500_000_000))
for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[name]='1'
import copy
import csv
import hashlib
import json
import random
import sys
from collections import Counter,defaultdict
from itertools import combinations,combinations_with_replacement,product
from pathlib import Path
from functools import lru_cache
import early
from balanced import prefix_code,is_laminar
from build_evidence import compute
from cells import hidden_problem
from checkpoint import base,budget,snapshot
from finite_model import inputs,frames
from progressive import full_bits,prefix_bits
from v30_model import start,jump
from v30_graphs import make,relabel,decode
from v37_certificate import verify_instance
from verify import check_code,verify_all

ROOT=Path(__file__).resolve().parent
TIMES=(30,54,55,56,57,76,78,98,108,114,140)
STORAGES=(30,54,55,56,57)
RINGS=(76,108,139,149,151,155)


def property_check(n,families):
    labels,length=prefix_code(n,*families)
    assert length==max(0,(n-1).bit_length())
    assert len(set(labels))==n and all(0<=x<1<<length for x in labels)
    for cell in set.union(*(set(f) for f in families)):
        b=(len(cell)-1).bit_length()
        assert len({labels[v]%(1<<b) for v in cell})==len(cell)
        for h in range(length+1):
            loads=Counter(labels[v]%(1<<h) for v in cell)
            assert max(loads.values())<=(len(cell)+(1<<h)-1)//(1<<h)


def generic_checks():
    exact=0;family_counts={}
    for n in range(1,5):
        candidates=[frozenset(v) for k in range(2,n) for v in combinations(range(n),k)]
        families=[]
        for flags in product((0,1),repeat=len(candidates)):
            family=tuple(c for c,flag in zip(candidates,flags) if flag)
            if is_laminar(family):families.append(family)
        family_counts[str(n)]=len(families)
        for first in families:
            for second in families:
                property_check(n,(first,second));exact+=1
    rng=random.Random(38057)
    def tree(vertices):
        if len(vertices)<2:return {frozenset(vertices)}
        items=list(vertices);rng.shuffle(items);cut=rng.randrange(1,len(items))
        return {frozenset(vertices)}|tree(items[:cut])|tree(items[cut:])
    for _ in range(1000):
        n=rng.randrange(2,41)
        property_check(n,(tree(range(n)),tree(range(n))))
    triangle=({0,1},{1,2},{0,2})
    assert not any(all(bits[a]!=bits[b] for a,b in [tuple(c) for c in triangle])
                   for bits in product((0,1),repeat=3))
    return dict(exhaustive_family_counts=family_counts,exhaustive_pairs=exact,
                random_pairs=1000,three_family_assignments_rejected=8)


def evidence_checks():
    outputs=compute()
    for name,obj in outputs.items():
        assert (ROOT/name).read_bytes()==(json.dumps(obj,indent=2)+'\n').encode(),name
    stats=verify_all()
    # Compare construction cells to the inherited schedule enumerator.
    comparisons=0
    for rec in outputs['catalog.json']:
        m,c,s=rec['m'],rec['cap'],rec['storage']
        saved,families=early.hidden_families(m,c,s)
        reference,records=hidden_problem(m,c,s)
        assert saved==reference
        assert set.union(*(set(f) for f in families))=={frozenset(v) for v,*_ in records}
        comparisons+=len(records)
        # Every odd storage has exactly the same saved masks and cell family.
        odd_saved,odd_records=hidden_problem(m,c,s+1)
        assert saved==odd_saved
        assert {frozenset(v) for v,*_ in records}=={frozenset(v) for v,*_ in odd_records}
    stats['inherited_cell_comparisons']=comparisons
    return stats


def graph_checks(n,cases,times,complete):
    data=frames(n,cases,times);totals=Counter()
    for s in STORAGES:
        saved_rows=data[s][0]
        descriptors={row:snapshot(row,s) for row in set(saved_rows)}
        streams={row:early.encode(row,s) for row in descriptors}
        for t in (t for t in times if t>=s):
            final_rows,_,labels=data[t]
            groups=defaultdict(set)
            for a,b,label in zip(saved_rows,final_rows,labels):groups[b,label].add(a)
            maximum=0
            for (b,label),actual in groups.items():
                word,size,states=early.cell(b,label,s,t)
                expected={(word,x) for x in states}
                observed={descriptors[a] for a in actual}
                assert expected==observed
                bits=(size-1).bit_length();maximum=max(maximum,bits)
                assert early.read_bits(b,label,s,t)==bits
                vals=[early.symbol(n,s,state) for state in states]
                assert len({v%(1<<bits) for v in vals})==size
                if bits:
                    assert len({v%(1<<(bits-1)) for v in vals})<size
                    totals['one_bit_short_collisions']+=1
                for a in actual:
                    stream=streams[a];assert len(stream)==full_bits(n,s)
                    assert early.recover(b,label,stream[:bits],s,t)==descriptors[a]
                    common=prefix_bits(n,s,t)
                    assert early.recover(b,label,stream[:common],s,t,'global')==descriptors[a]
                    totals['checkpoint_decodings']+=1
                totals['cells']+=1
            if complete:assert maximum==prefix_bits(n,s,t)
            totals['time_pairs']+=1;totals['input_time_pairs']+=len(cases)
    return dict(N=n,initial_cases=len(cases),complete_family=complete,**totals)


def controls():
    controls=Counter()
    certificate=json.loads((ROOT/'obstruction_64.json').read_text())
    root=f"0:{(1<<len(certificate['saved']))-1}"
    for mutation in ('missing_branch','invalid_child','changed_cell'):
        bad=copy.deepcopy(certificate)
        if mutation=='missing_branch':bad['proof'][root]['branches'].pop()
        elif mutation=='invalid_child':bad['proof'][root]['branches'][0][1]=root
        else:bad['cells'][0]['vertices'].pop()
        try:verify_instance(bad)
        except (AssertionError,KeyError,ValueError):controls[mutation+'_rejected']+=1
        else:raise AssertionError('Undetected mutation '+mutation)
    good=next(r for r in json.loads((ROOT/'catalog.json').read_text()) if r['states']>2)
    bad=copy.deepcopy(good);bad['labels'][1]=bad['labels'][0]
    try:check_code(bad)
    except AssertionError:controls['colliding_label_rejected']+=1
    else:raise AssertionError('Undetected label collision')
    try:prefix_code(3,({0,1},{1,2}),())
    except ValueError:controls['nonlaminar_input_rejected']+=1
    else:raise AssertionError('Nonlaminar input accepted')
    @lru_cache(maxsize=50000)
    def array_snapshot(n,t,y):
        gaps=(44+2*y[0],)+tuple(32+2*(b-a) for a,b in zip(y,y[1:]))
        return snapshot(jump(start(n,(1,2,4,1),gaps),t),t)
    for n in (155,156,165,203,307):
        for s in range(64,78):
            for rec in certificate['cells']:
                d,t,final=rec['d'],rec['time'],rec['final'];j=final.count(None)
                upper=min(final[j] if j<3 else budget(n,3),(t-base(j))//2)
                actual=set()
                for tail in combinations_with_replacement(range(d,upper+1),j-1):
                    y=(d,)+tail+tuple(final[j:])
                    assert array_snapshot(n,t,y)==((1,2,4,1),tuple(final))
                    actual.add(array_snapshot(n,s,y)[1])
                expected=set()
                for v in rec['vertices']:
                    _,a,b=certificate['saved'][v]
                    expected.add((None,None if s>=76 and a==0 else a,b))
                assert actual==expected
                controls['embedded_obstruction_cells']+=1
    for s in range(64,78):
        for y in combinations_with_replacement(range(9),3):
            word,state=array_snapshot(155,s,y)
            recovered=(y[0] if state[0] is None else state[0],
                       0 if state[1] is None else state[1],state[2])
            assert word==(1,2,4,1) and recovered==y
            controls['checkpoint_history_initial_recoveries']+=1
    n,s,t=149,56,108
    row=jump(start(n,(1,2,4,1),(46,32,40)),t)
    _,size,states=early.cell(row,(46,False),s,t)
    assert size==15 and early.read_bits(row,(46,False),s,t)==4 and full_bits(n,s)==5
    controls['storage_56_repair']+=1
    for n,gaps,s in [(149,(46,36,36),56),(155,(48,34,38),57)]:
        row=jump(start(n,(1,2,4,1),gaps),s)
        adjacency,_,_=make(row)
        restored=decode(relabel(adjacency,3800+n))
        assert early.encode(row,s)==early.encode(restored,s)
        controls['relabelled_adjacency_controls']+=1
    for row in csv.DictReader((ROOT/'SOURCES.csv').open()):
        assert hashlib.sha256((ROOT/row['member']).read_bytes()).hexdigest()==row['member_sha256']
        controls['inherited_hashes']+=1
    return dict(controls)


def results():
    out=dict(generic=generic_checks(),evidence=evidence_checks(),rings=[],higher_dimensions=[])
    for n in RINGS:
        print('Complete initial family N =',n,flush=True)
        out['rings'].append(graph_checks(n,list(inputs(n)),TIMES,True))
    for m in range(4,9):
        cap=3;n=75+32*(m-1)+2*cap
        q=tuple((1,2,4)[i%3] for i in range(m+1));cases=[]
        for y in combinations_with_replacement(range(cap+1),m):
            gaps=(44+2*y[0],)+tuple(32+2*(b-a) for a,b in zip(y,y[1:]))
            cases.append((q,gaps,y))
        times=tuple(sorted(set(TIMES)|{base(m)+2*cap,base(m)+2*cap+1}))
        print('Fixed-word full-coordinate family m =',m,'N =',n,flush=True)
        out['higher_dimensions'].append(graph_checks(n,cases,times,False))
    out['controls']=controls()
    return out


if __name__=='__main__':
    if not __debug__:raise RuntimeError('Assertions must be enabled')
    if sys.argv[1:] not in ([],['--write-evidence']):
        raise SystemExit('Usage: python -B check.py [--write-evidence]')
    data=(json.dumps(results(),indent=2)+'\n').encode()
    if sys.argv[1:]:(ROOT/'results.json').write_bytes(data)
    else:assert (ROOT/'results.json').read_bytes()==data
    print(('WROTE' if sys.argv[1:] else 'PASS'),'results.json',flush=True)
