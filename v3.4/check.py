"""Recompute test evidence and compare with the shipped JSON and two CSV files."""
import csv
import io
import json
from collections import Counter, defaultdict
from itertools import combinations_with_replacement
from pathlib import Path

from checkpoint import snapshot
from finite_model import frames, inputs, orbit
from late_checkpoint import (alphabet, base, candidate_classes, caps, encode,
                             recover, redundancy_time, signature_count)
from v30_graphs import decode as graph_decode, make, relabel
from v30_model import jump, start

ROOT = Path(__file__).resolve().parent


def csv_text(rows):
    buf = io.StringIO()
    csv.writer(buf, lineterminator='\n').writerows(rows)
    return buf.getvalue()


def finite_run(n, cases, times, *, full, fixed_t=None):
    data = frames(n, cases, times)
    totals = Counter()
    timeline = []
    for s in times:
        gs = data[s][0]
        descriptors = {row: snapshot(row, s) for row in set(gs)}
        assert len(set(descriptors.values())) == len(descriptors)
        for t in ([fixed_t] if fixed_t is not None else [u for u in times if u >= s]):
            gt, histories, labels = data[t]
            enc = {row: encode(row,s,t) for row in descriptors}
            cards = defaultdict(set)
            actual = defaultdict(set)
            recovered = {}
            for i,(a,b,h,label) in enumerate(zip(gs,gt,histories,labels)):
                token = enc[a]
                cards[b,h].add(a)
                actual[a,b,label].add(cases[i][:2])
                key = (b,label,token)
                if key not in recovered:
                    recovered[key] = recover(b,label,token,s,t)
                assert recovered[key] == descriptors[a]
            empirical = max(map(len,cards.values()))
            formula = alphabet(n,s,t)
            assert empirical == formula
            assert set(enc.values()) == set(range(formula))
            assert (formula == 1) == (s >= redundancy_time(n,t))
            totals['time_pairs'] += 1
            totals['input_time_pairs'] += len(cases)
            totals['late_input_time_pairs'] += len(cases) if s >= 78 and n >= 109 else 0
            if n == 120 and t == 98:
                for (a,b,label),expected in actual.items():
                    observed = set(candidate_classes(n,s,recovered[b,label,enc[a]],label))
                    assert observed == expected
                    totals['exact_list_comparisons'] += 1
                timeline.append((s,formula,(formula-1).bit_length(),len(actual),
                                 sum(len(v)==1 for v in actual.values()),max(map(len,actual.values()))))
            if not full:
                # There is one final cell per selected word. Both worst-case cells are included.
                by_word = {len(snapshot(b,t)[0])-1:len(values) for (b,_),values in cards.items()}
                assert by_word == {j:signature_count(j,c,s) for j,c in caps(n,t)}
                timeline.append((s,by_word[2],by_word[3],formula))
    return dict(N=n, classes=len(cases), times=times, **totals), timeline


def algebra_control():
    count = 0
    schedules = 0
    for j in range(2,9):
        for cap in range(6):
            seqs = list(combinations_with_replacement(range(cap+1), j-1))
            schedules += len(seqs)
            # Covers both sides of each completion for each varying index.
            times = {30} | {base(i)+2*v+d for i in range(2,j+1)
                            for v in range(cap+1) for d in (-1,0,1)}
            for s in sorted(times):
                patterns = {tuple(y for i,y in enumerate(ys,2) if base(i)+2*y>s) for ys in seqs}
                assert signature_count(j,cap,s) == len(patterns)
                count += 1
    return dict(schedules=schedules, block_counts=count)


def adjacency_control():
    cases = [((1,2,4),(44,32)),((1,2,4),(44,34)),((1,2,4),(44,36))]
    tested = 0
    for word,gaps in cases:
        seed = start(120,word,gaps)
        saved = {}
        for u in (77,78,80,88,98):
            row = jump(seed,u)
            adjacency,_,_ = make(row)
            raw = graph_decode(relabel(adjacency,721+u))
            assert orbit(bytes(raw)) == orbit(bytes(row))
            saved[u] = raw
            tested += 1
        for s,row in saved.items():
            token = encode(row,s,98)
            desc = recover(saved[98],(44,False),token,s,98)
            assert desc == snapshot(row,s)
            assert (word,gaps) in set(candidate_classes(120,s,desc,(44,False)))
    return tested


def compute():
    rings=[]
    timeline=[]
    for n in (76,108,109,120,141,147):
        times = (list(range(30,99)) if n == 120 else
                 sorted({30,55,76,77,78,79,80,87,88,89,97,98,99,101,108,120}))
        ring, rows = finite_run(n,list(inputs(n)),times,full=True)
        rings.append(ring)
        timeline.extend(rows)
    # At N=161 both extremal final cells, with d=0, are included in their entirety.
    cases = []
    for word, tail_length, cap in [((1,2,4),1,27),((1,2,4,1),2,11)]:
        for tail in combinations_with_replacement(range(cap+1), tail_length):
            y = (0,)+tail
            gaps = (44,) + tuple(32+2*(b-a) for a,b in zip(y,y[1:]))
            cases.append((word, gaps, y))
    control, switches = finite_run(161,cases,list(range(30,141)),full=False,fixed_t=140)
    return {
        'results.json': json.dumps(dict(rings=rings, control_161=control,
                           algebra=algebra_control(), full_adjacency_graphs=adjacency_control()), indent=2)+'\n',
        'timeline_120.csv': csv_text([('s','symbols','fixed_bits','joint_cells','unique_inputs','max_list'), *timeline]),
        'timeline_161.csv': csv_text([('s','two_gap_cell','three_gap_cell','symbols'), *switches])
    }


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Use enabled assertions')
    for name, text in compute().items():
        if text.encode() != (ROOT / name).read_bytes():
            raise AssertionError(name)
    print('PASS results.json, timeline_120.csv, timeline_161.csv')
