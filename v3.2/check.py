"""Literal updates and weighted fibre checks. Run python -B check.py (NumPy)."""
import csv
import io
import json
import sys
from collections import Counter, defaultdict
from itertools import combinations_with_replacement, product
from pathlib import Path
import numpy as np
from observe import PERM, canonical_window
from v30_model import start
from v30_graphs import make, relabel, decode
from inverse import alphabet, base, observed, snapshot_weights, symbol, weights

ROOT = Path(__file__).resolve().parent
if not __debug__:
    raise RuntimeError('Run with assertions enabled')


def schedules(count, total, first):
    if count == 0:
        yield ()
        return
    for gap in range(first, total - 32*(count-1) + 1, 2):
        for tail in schedules(count-1, total-gap, 32):
            yield (gap,) + tail


def cases(N):
    yield ((1,), ())
    U = 2*((N-31)//2)
    for m in range(1, 2+(U-44)//32):
        words = [q for q in product((1,2,4), repeat=m+1)
                 if bytes(q) == min(bytes(q).translate(p) for p in PERM)]
        for gaps in schedules(m, U, 44):
            for word in words:
                yield word, gaps


def update_table():
    out = []
    for five in product(range(8), repeat=5):
        digit = five[2]
        for lane in (1,2,4):
            count = (five[2] & (7-lane)).bit_count()
            count += sum(bool(five[i] & lane) for i in (0,1,3,4))
            if 2 <= count <= 4:
                digit ^= lane
        out.append(digit)
    return np.array(out, dtype=np.uint8)


def update(a, table):
    idx = np.roll(a, 2, axis=1).astype(np.uint16)
    for shift in (1,0,-1,-2):
        idx = 8 * idx + np.roll(a, shift, axis=1)
    return table[idx]


def global_key(row):
    b = bytes(row)
    candidates = []
    for orient in (b, b[::-1]):
        for perm in PERM:
            rotated = orient.translate(perm)
            both = rotated + rotated
            candidates.append(min(both[i:i+len(b)] for i in range(len(b))))
    return min(candidates)


def fixed_time(N, t, a, inputs, history_ids, trajectories, full_graphs):
    fibres = defaultdict(Counter)
    raw = {}
    words = {}
    history_to_id = {}
    for row, (word, gaps), hid in zip(a, inputs, history_ids):
        graph = global_key(row)
        history = (gaps[0], word[0]==word[1]) if gaps else None
        fibres[graph][history] += 1
        assert observed(history,t) not in history_to_id or history_to_id[observed(history,t)] == hid
        history_to_id[observed(history,t)] = hid
        raw.setdefault(graph, row)
        if t == 98 and N == 120:
            assert graph not in words or words[graph]==word
            words[graph] = word
    assert len(set(history_to_id.values()))==len(history_to_id)
    sample_graph = global_key(a[(37*t) % len(inputs)]) if full_graphs else None
    for graph, counts in fibres.items():
        # Feed the fully canonical (possibly rotated, reflected, renamed) row.
        assert snapshot_weights(graph,t) == dict(counts)
        assert len({observed(h,t) for h in counts})==len(counts)
        assert len({symbol(observed(h,t),N,t) for h in counts}) == len(counts)
        if graph == sample_graph:
            g, _, _ = make(list(map(int,raw[graph])))
            unlabelled = decode(relabel(g,73+t))
            assert global_key(unlabelled)==graph
            assert snapshot_weights(unlabelled,t)==dict(counts)
    max_hist = max(map(len, fibres.values()))
    assert max_hist == alphabet(N,t)
    record = [t,len(history_to_id),len(fibres),sum(map(len,fibres.values())),max_hist,
              max(max(c.values()) for c in fibres.values()),sum(sum(c.values()) for c in fibres.values())]
    if trajectories is not None:
        trajectories.append(record)
    return record, ({w:dict(fibres[g]) for g,w in words.items()} if words else None)


def run_ring(N, times, table, main=False):
    inputs = list(cases(N))
    a = np.array([start(N,q,g) for q,g in inputs], dtype=np.uint8)
    history_ids = [0]*len(inputs)
    windows = np.arange(-17,24) % N
    timeline = [] if main else None
    checked = snapshots = decoded = 0
    late = None
    for t in range(max(times)+1):
        views = {}
        history_ids = [views.setdefault((prev,canonical_window(row)),len(views))
                       for prev,row in zip(history_ids,a[:,windows])]
        if t in times:
            rebuild = main and t in {30,31,54,55,56,75,76,77,78,88,98,106}
            rec, matrix = fixed_time(N,t,a,inputs,history_ids,timeline,rebuild)
            if matrix is not None:
                late = matrix
            checked += len(inputs)
            snapshots += rec[2]
            decoded += int(rebuild)
        if t < max(times):
            a = update(a,table)
    summary = dict(N=N,inputs=len(inputs),updates=sorted(times),checked_input_frames=checked,
                   weighted_graph_columns=snapshots,renumbered_full_graphs=decoded)
    return summary,timeline,late


def prefix_checks():
    # Independently enumerate entire weakly increasing schedules and discard
    # coordinates by their actual completion times.
    blocks = columns = 0
    for m in range(1,8):
        for B in range(5):
            U = 44+32*(m-1)+2*B
            N = U+32
            for t in sorted({30, *[base(i)+j for i in range(1,m+1) for j in range(-1,2*B+2)]}):
                observed_counts = defaultdict(Counter)
                for y in combinations_with_replacement(range(B+1),m):
                    suffix = tuple(b for i,b in enumerate(y,1) if base(i)+2*b>t)
                    observed_counts[suffix][y[0]] += 1
                for suffix, counts in observed_counts.items():
                    assert weights(N,m,t,suffix)==dict(counts)
                    columns += 1
                blocks += 1
    return dict(settings=blocks,suffix_columns=columns)


def csv_text(header, rows):
    stream=io.StringIO()
    writer=csv.writer(stream,lineterminator='\n')
    writer.writerow(header)
    writer.writerows(rows)
    return stream.getvalue()


def generate():
    table=update_table()
    stats, timeline, matrix=run_ring(120,set(range(30,107)),table,True)
    all_stats=[stats]
    for N in (76,78,110,146):
        U=2*((N-31)//2)
        times={30,31,53,54,55,56,75,76,77,78,98,99,100,101,102,U-13,U,U+9,U+10,U+11}
        all_stats.append(run_ring(N,times,table)[0])
    words=sorted(matrix,key=lambda w:(len(w),w))
    rows=[]
    histories=[None]+[(D,same) for D in range(44,89,2) for same in (True,False)]
    for h in histories:
        rows.append([('one' if h is None else f'{h[0]}-{"equal" if h[1] else "different"}'),
                     *[matrix[w].get(h,0) for w in words]])
    cells=[w for r in rows for w in r[1:] if w]
    assert len(cells)==82 and sum(cells)==187 and cells.count(1)==52 and max(cells)==7
    column_totals=[sum(r[j+1] for r in rows) for j in range(len(words))]
    assert column_totals==[1,23,23,28,28,28,28,28]
    assert timeline[56-30][4]==2 and timeline[78-30][5]==2
    summary=dict(rings=all_stats,prefix_checks=prefix_checks(),cell_count_histogram=dict(sorted(Counter(cells).items())),
                 late_column_totals=column_totals)
    return {'results.json':json.dumps(summary,indent=2)+'\n',
            'timeline_120.csv':csv_text(['update','past_histories','global_graphs','occupied_pairs',
                          'max_histories_per_graph','max_inputs_per_pair','inputs'],timeline),
            'incidence_120_t98.csv':csv_text(['history',*[''.join(map(str,w)) for w in words]],rows)}


if __name__=='__main__':
    if sys.argv[1:]:
        raise SystemExit('Usage: python -B check.py')
    outputs = generate()
    for name, data in outputs.items():
        assert (ROOT/name).read_bytes() == data.encode('utf8'), name
    print('PASS', ', '.join(outputs), flush=True)
