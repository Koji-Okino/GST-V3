"""Graph-input checks, exact candidate sets, frozen records and negative controls."""
import os
import resource
resource.setrlimit(resource.RLIMIT_AS,(27_500_000_000,27_500_000_000))
for name in ('OPENBLAS_NUM_THREADS','OMP_NUM_THREADS','MKL_NUM_THREADS'):
    os.environ[name]='1'
import copy
import json
import sys
from pathlib import Path
from collections import Counter, defaultdict
from itertools import combinations_with_replacement
import repair
from checkpoint import snapshot, budget
from finite_model import inputs, frames
from progressive import full_bits, prefix_bits
from v30_model import start, jump
from v30_graphs import make, relabel, decode
from verify import verify_all, verify_tables
from v37_certificate import verify_instance

ROOT=Path(__file__).resolve().parent
TIMES=(62,63,64,75,76,77,78,97,98,109,110,111,112,113,114,124,134,135)


def graph_checks(n):
    cases=list(inputs(n));data=frames(n,cases,TIMES);counts=Counter()
    for s in (62,63):
        saved_rows=data[s][0]
        descriptions={row:snapshot(row,s) for row in set(saved_rows)}
        streams={mode:{row:repair.encode(row,s,mode) for row in descriptions}
                 for mode in ('six','seven')}
        assert full_bits(n,s)==6
        for t in (v for v in TIMES if v>=s):
            final_rows,_,histories=data[t];groups=defaultdict(set)
            for a,b,h in zip(saved_rows,final_rows,histories):
                groups[b,h].add(a)
            maximum_beta=0;maximum_read=dict(six=0,seven=0)
            for (b,h),actual in groups.items():
                word, states=repair.cell(b,h,s,t)
                assert {(word,v) for v in states}=={descriptions[a] for a in actual}
                beta=(len(states)-1).bit_length();maximum_beta=max(maximum_beta,beta)
                for mode in ('six','seven'):
                    length=repair.read_bits(b,h,s,t,mode)
                    d=None if h is None else (h[0]-44)//2
                    expected_exception=(len(word)==4 and snapshot(b,t)[1]==(None,None,None) and
                        ((mode=='six' and t in (110,111) and d==2) or
                         (mode=='seven' and t>=114 and d==0)))
                    assert length==beta+int(expected_exception),(n,s,t,mode,h,states)
                    values=[repair.symbol(n,s,v,mode) for v in states]
                    assert len({v%(1<<length) for v in values})==len(states)
                    if length:
                        assert len({v%(1<<(length-1)) for v in values})<len(states)
                        counts[mode+'_shortest_prefix_checks']+=1
                    for a in actual:
                        stream=streams[mode][a]
                        assert len(stream)==(6 if mode=='six' else 7)
                        assert repair.recover(b,h,stream[:length],s,t,mode)==descriptions[a]
                        counts[mode+'_recoveries']+=1
                    common=prefix_bits(n,s,t)+(1 if mode=='seven' and t>=114 else 0)
                    assert len({v%(1<<common) for v in values})==len(states)
                    counts[mode+'_common_prefix_checks']+=1
                    counts[mode+'_exceptional_cells']+=int(expected_exception)
                    maximum_read[mode]=max(maximum_read[mode],length)
                counts['candidate_set_checks']+=1
            assert maximum_beta==prefix_bits(n,s,t)
            assert maximum_read['six']==maximum_beta
            assert maximum_read['seven']==maximum_beta+int(t>=114)
            counts['time_pairs']+=1;counts['input_time_checks']+=len(cases)
    return dict(N=n,initial_cases=len(cases),complete_family=True,**counts)


def controls():
    counts=Counter()
    # Every coordinate tuple and integer horizon, for one fixed word per dimension.
    for n in (155,156):
        for m,word in [(1,(1,2)),(2,(1,2,4)),(3,(1,2,4,1))]:
            cap=budget(n,m)
            for y in combinations_with_replacement(range(cap+1),m):
                gaps=(44+2*y[0],)+tuple(32+2*(y[i]-y[i-1]) for i in range(1,m))
                initial=start(n,word,gaps)
                for s in (62,63):
                    saved=jump(initial,s);expected=snapshot(saved,s)
                    streams={mode:repair.encode(saved,s,mode) for mode in ('six','seven')}
                    for t in range(s,136):
                        row=jump(initial,t)
                        history=(gaps[0],word[0]==word[1]) if t>=gaps[0]-13 else None
                        for mode in ('six','seven'):
                            length=repair.read_bits(row,history,s,t,mode)
                            assert repair.recover(row,history,streams[mode][:length],s,t,mode)==expected
                            counts['integer_horizon_recoveries']+=1
    for n,s,mode in [(155,62,'six'),(156,63,'six'),(155,63,'seven'),(156,62,'seven')]:
        row=jump(start(n,(1,2,4,1),(48,34,38)),s)
        adjacency,_,_=make(row);renamed=decode(relabel(adjacency,31000+n+s))
        assert repair.encode(row,s,mode)==repair.encode(renamed,s,mode)
        counts['relabelled_adjacency_controls']+=1
    document=json.loads((ROOT/'one_cell.json').read_text())
    for mode in ('six','seven'):
        bad=copy.deepcopy(document);bad[mode]['labels'][1]=bad[mode]['labels'][0]
        try:verify_tables(bad)
        except AssertionError:counts['negative_controls']+=1
        else:raise AssertionError('Colliding labels accepted')
        bad=copy.deepcopy(document)
        row=next(r for r in bad[mode]['profile'] if r['read_bits']>r['lower_bits'])
        row['read_bits']-=1
        try:verify_tables(bad)
        except AssertionError:counts['negative_controls']+=1
        else:raise AssertionError('False optimality accepted')
    cert=json.loads((ROOT/'obstruction62.json').read_text())
    cert['proof'][f'0:{(1<<45)-1}']['branches'].pop()
    try:verify_instance(cert)
    except AssertionError:counts['negative_controls']+=1
    else:raise AssertionError('Incomplete proof accepted')
    for args in [(154,62,62,'six'),(157,62,62,'six'),(155,61,62,'six'),
                 (155,62,61,'six'),(155,62,62,'invalid')]:
        try:repair.domain(*args)
        except ValueError:counts['negative_controls']+=1
        else:raise AssertionError('Invalid domain accepted')
    return dict(counts)


def results():
    out=dict(evidence=verify_all(),rings=[])
    for n in (155,156):
        print('Direct complete initial family N =',n,flush=True)
        out['rings'].append(graph_checks(n))
    print('Inherited-jump controls and negative controls',flush=True)
    out['controls']=controls()
    return out


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    if sys.argv[1:] not in ([],['--write-evidence']):
        raise SystemExit('Use [--write-evidence]')
    data=(json.dumps(results(),indent=2)+'\n').encode()
    if sys.argv[1:]:
        (ROOT/'results.json').write_bytes(data)
    else:
        assert (ROOT/'results.json').read_bytes()==data
    print(('WROTE' if sys.argv[1:] else 'PASS'),'results.json')
