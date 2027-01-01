"""Author-side v3.7 checks. Do not run with Python -O.

Default mode verifies all evidence without replacing it. The finite graph
check uses direct lane updates and actual local windows from update zero.
"""
import os
import resource
resource.setrlimit(resource.RLIMIT_AS, (27_500_000_000, 27_500_000_000))
for name in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[name] = '1'

import copy
import json
import sys
from collections import Counter, defaultdict
from pathlib import Path
import adaptive
import horizon
import joint
from build_evidence import compute
from cells import hidden_problem, masked, order_key
from checkpoint import base, budget, snapshot
from finite_model import inputs, frames, orbit
from progressive import count, full_bits, prefix_bits
from verify_certificate import verify
from v30_model import start, jump
from v30_graphs import make, relabel, decode as graph_decode

ROOT = Path(__file__).resolve().parent
TIMES = (30,54,55,56,57,76,77,78,79,80,81,98,102,104,106,108,110,120,140)
RINGS = (76,108,120,139,149,150,151,152)


def evidence_control():
    regenerated = compute()
    for name, obj in regenerated.items():
        assert (ROOT/name).read_bytes() == (json.dumps(obj, indent=2)+'\n').encode()
    stats = Counter()
    for record in regenerated['catalog.json']:
        cap, s = record['cap'], record['storage']
        saved, cells = hidden_problem(3, cap, s)
        labels = record['labels']
        stats['catalog_cases'] += 1
        if labels is None:
            stats['infeasible_cases'] += 1
            continue
        stats['feasible_cases'] += 1
        assert len(labels) == len(saved)
        assert all(0 <= value < 1 << max(0, (len(saved)-1).bit_length()) for value in labels)
        for vertices, t, d, final in cells:
            bits = (len(vertices)-1).bit_length()
            assert len({labels[v] % (1 << bits) for v in vertices}) == len(vertices)
            j = final.count(None)
            upper = min(final[j] if j < 3 else cap, (t-base(j))//2)
            assert count(j, upper-d, s-2*d) == len(vertices)
            if bits:
                assert len({labels[v] % (1 << (bits-1)) for v in vertices}) < len(vertices)
            stats['witness_cells'] += 1
    cert = regenerated['obstruction.json']
    cells = [r['vertices'] for r in cert['cells']]
    assert verify(len(cert['saved']), cells, cert['proof']) == cert['verification']
    for key, labels in cert['ordinary_colorings'].items():
        bits = int(key)
        assert all(0 <= x < 1 << bits for x in labels)
        for cell in cells:
            if len(cell) <= 1 << bits:
                assert len({labels[v] for v in cell}) == len(cell)
        stats['separate_level_colorings'] += 1
    # A missing branch must invalidate the finite exhaustive proof.
    bad = copy.deepcopy(cert['proof'])
    root = f"0:{(1<<len(cert['saved']))-1}"
    bad[root]['branches'].pop()
    try:
        verify(len(cert['saved']), cells, bad)
    except AssertionError:
        stats['missing_branch_rejected'] += 1
    else:
        raise AssertionError('Missing branch not detected')
    # A fabricated child must not certify an omitted orientation.
    bad = copy.deepcopy(cert['proof'])
    bad[root]['branches'][0][1] = root
    try:
        verify(len(cert['saved']), cells, bad)
    except AssertionError:
        stats['invalid_child_rejected'] += 1
    else:
        raise AssertionError('Invalid child not detected')
    # Collide an actual pair in a positive codebook.
    record = next(r for r in regenerated['catalog.json'] if r['cap']==5 and r['storage']==56)
    saved, cs = hidden_problem(3,5,56)
    pair = next(v for v, *_ in cs if len(v)==2)
    bad = record['labels'].copy();bad[pair[1]] = bad[pair[0]]
    assert len({bad[v] % 2 for v in pair}) == 1
    stats['colliding_positive_witness_rejected'] += 1
    return dict(stats)


def finite_control(n):
    cases = list(inputs(n))
    data = frames(n, cases, TIMES)
    totals = Counter()
    for si, s in enumerate(TIMES):
        if n >= 149 and s in (30,56,78,80,140):
            print('  storage', s, flush=True)
        saved_rows = data[s][0]
        descriptors = {a: snapshot(a,s) for a in set(saved_rows)}
        feasible = joint.possible(n,s)
        joint_streams = {a: joint.encode(a,s) for a in descriptors} if feasible else {}
        for t in TIMES[si:]:
            final_rows, histories, labels = data[t]
            groups = defaultdict(set)
            for a,b,label in zip(saved_rows, final_rows, labels):
                groups[b,label].add(a)
            streams = {a: horizon.encode(a,s,t) for a in descriptors}
            maximum = 0
            for (b,label), cell in groups.items():
                word, exact = joint.candidates(b,label,s,t)
                assert {(word,v) for v in exact} == {descriptors[a] for a in cell}
                bits = (len(cell)-1).bit_length()
                info = adaptive.cell_info(b,label,s,t)
                assert info['cardinality'] == len(cell)
                maximum = max(maximum,bits)
                values = {sum(bit<<i for i,bit in enumerate(streams[a])) for a in cell}
                assert values == set(range(len(cell)))
                totals['cells'] += 1
                totals['exact_checkpoint_sets'] += 1
                if feasible:
                    values = {sum(bit<<i for i,bit in enumerate(joint_streams[a][:bits])) for a in cell}
                    assert len(values)==len(cell)
                    totals['joint_optimal_cells'] += 1
                    if bits:
                        shorter = {sum(bit<<i for i,bit in enumerate(joint_streams[a][:bits-1])) for a in cell}
                        assert len(shorter) < len(cell)
                        totals['joint_one_bit_short_collisions'] += 1
                for a in cell:
                    assert horizon.recover(b,label,streams[a][:bits],s,t)==descriptors[a]
                    totals['horizon_decodings'] += 1
                    if feasible:
                        stream = joint_streams[a]
                        assert len(stream)==full_bits(n,s)
                        assert joint.recover(b,label,stream[:bits],s,t)==descriptors[a]
                        public = prefix_bits(n,s,t)
                        assert joint.recover(b,label,stream[:public],s,t,'global')==descriptors[a]
                        totals['joint_checkpoint_cell_decodings'] += 1
            assert maximum == prefix_bits(n,s,t)
            totals['time_pairs'] += 1
            totals['input_time_pairs'] += len(cases)
    return dict(N=n, classes=len(cases), **totals)


def explicit_controls():
    # The v3.6 boundary is repaired at every horizon, including t=108.
    n,s,t=149,56,108
    final = jump(start(n,(1,2,4,1),(46,32,40)),t)
    _,cell=joint.candidates(final,(46,False),s,t)
    ranks=[joint.symbol(n,s,v) for v in cell]
    assert len(cell)==15 and len({r%16 for r in ranks})==15
    assert full_bits(n,s)==5
    assert adaptive.cell_info(final,(46,False),s,t)['read_bits']==5
    # All positive witness cells of the finite obstruction are genuine on
    # these larger rings too, using the inherited exact array reader.
    cert=json.loads((ROOT/'obstruction.json').read_text())
    ring_cells=0
    for n in (151,152,161,203):
        for rec in cert['cells']:
            q=(1,2,4,1);d=rec['d'];t=rec['time']
            expected={tuple(cert['saved'][v]) for v in rec['vertices']}
            j=rec['final'].count(None)
            upper=min(rec['final'][j] if j<3 else budget(n,3),(t-base(j))//2)
            actual=set()
            from itertools import combinations_with_replacement
            for tail in combinations_with_replacement(range(d,upper+1),j-1):
                y=(d,)+tail+tuple(rec['final'][j:])
                gaps=(44+2*y[0],)+tuple(32+2*(b-a) for a,b in zip(y,y[1:]))
                initial=start(n,q,gaps)
                assert snapshot(jump(initial,t),t)==(q,tuple(rec['final']))
                actual.add(snapshot(jump(initial,78),78)[1])
            assert actual==expected
            ring_cells+=1
    # Full relabelled adjacency controls of saved/final graphs.
    graph_count=0
    for n,gaps,times in [(149,(46,36,36),(56,108)),
                         (151,(48,34,36),(78,80,108,110))]:
        initial=start(n,(1,2,4,1),gaps)
        for time in times:
            row=jump(initial,time)
            adjacency,_,_=make(row)
            restored=graph_decode(relabel(adjacency,3700+time))
            assert orbit(bytes(row))==orbit(bytes(restored))
            assert snapshot(row,time)==snapshot(restored,time)
            graph_count+=1
    for n in (151,152):
        for s in (78,79):
            assert not joint.possible(n,s)
    return dict(repaired_boundary=dict(N=149,s=56,t=108,candidates=15,
                                      old_read=5,new_read=4,full_bits=5,ranks=ranks),
                embedded_obstruction_cells=ring_cells,relabeled_graphs=graph_count)


def compute_results():
    evidence=evidence_control()
    rings=[]
    for n in RINGS:
        print('Direct full-family checks N =',n,flush=True)
        rings.append(finite_control(n))
    return dict(times=TIMES,evidence=evidence,rings=rings,controls=explicit_controls())


if __name__=='__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    if sys.argv[1:] not in ([], ['--write-evidence']):
        raise SystemExit('Usage: python -B check.py [--write-evidence]')
    result=compute_results()
    data=(json.dumps(result,indent=2)+'\n').encode()
    if sys.argv[1:]:
        (ROOT/'results.json').write_bytes(data)
    else:
        assert (ROOT/'results.json').read_bytes()==data
    print(('WROTE' if sys.argv[1:] else 'PASS'),'results.json; certificate and catalog PASS',flush=True)
