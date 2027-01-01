"""Replay finite evidence. Normal use: python -B check.py (requires NumPy)."""
import csv
import io
import json
from collections import Counter
from functools import lru_cache
from itertools import combinations_with_replacement, product
from pathlib import Path
import numpy as np

from checkpoint import alphabet, base, budget, canonical_word, decode, encode, first_loss, lossless, rank_tail, unrank_tail
from observe import PERM, canonical_window
from v30_model import start
from v30_graphs import make, decode as graph_decode, relabel


def inputs(n):
    yield (1,), (), ()
    upper = 2*((n-31)//2)
    m = 1
    while 44+32*(m-1) <= upper:
        words = sorted({canonical_word(w) for w in product((1,2,4), repeat=m+1)})
        def gap_lists(remaining, room, first):
            if remaining == 0:
                yield ()
            else:
                for g in range(first, room-32*(remaining-1)+1, 2):
                    for tail in gap_lists(remaining-1, room-g, 32):
                        yield (g,)+tail
        for gaps in gap_lists(m,upper,44):
            y = tuple((sum(gaps[:i])-44-32*(i-1))//2 for i in range(1,m+1))
            for w in words:
                yield w, gaps, y
        m += 1


def advance(rows):
    result = rows.copy()
    for lane in (1,2,4):
        near = sum(((rows & other) != 0).astype(np.uint8) for other in (1,2,4) if other!=lane)
        active = (rows & lane) != 0
        for shift in (-2,-1,1,2):
            near += np.roll(active, shift, axis=1)
        result ^= (lane*((near >= 2) & (near <= 4))).astype(np.uint8)
    return result


@lru_cache(maxsize=50000)
def orbit(row):
    n = len(row)
    ans = None
    for direction in (row, row[::-1]):
        for permutation in PERM:
            a = direction.translate(permutation)
            double = a+a
            test = min(double[i:i+n] for i in range(n))
            if ans is None or test < ans:
                ans = test
    return ans


def partition(items):
    ids = {}
    return tuple(ids.setdefault(k, len(ids)) for k in items)


def frames(n, cases, times):
    rows = np.array([start(n,w,g) for w,g,_ in cases], dtype=np.uint8)
    windows = np.arange(-17,24) % n
    history = (0,)*len(cases)
    result = {}
    for t in range(max(times)+1):
        history = partition((h, canonical_window(row)) for h,row in zip(history,rows[:,windows]))
        if t in times:
            labels = tuple((g[0],w[0]==w[1]) if g and t>=g[0]-13 else None for w,g,_ in cases)
            assert partition(labels) == history
            result[t] = (tuple(orbit(bytes(row)) for row in rows), history, labels)
        if t < max(times):
            rows = advance(rows)
    return result


def analyze(n, times, output):
    cases = list(inputs(n))
    data = frames(n, cases, times)
    losses = [first_loss(n, y) for _,_,y in cases]
    history_frames = pairs = candidate_pairs = coded = 0
    for s in sorted(times):
        gs,hs,_ = data[s]
        partition_s = partition(zip(gs,hs))
        sizes = Counter(partition_s)
        singleton = tuple(sizes[cell] == 1 for cell in partition_s)
        assert singleton == tuple(u is None or s<u for u in losses)
        assert all(singleton) == lossless(n,s)
        assert max(sizes.values()) == alphabet(n,s)
        if n == 120:
            output.append((s,len(set(gs)),len(sizes),sum(singleton),
                           len(cases)-sum(singleton),max(sizes.values())))
        history_frames += len(gs)
        for t in sorted(u for u in times if u>=s):
            gt, ht, labels = data[t]
            assert partition(zip(gs,gt,ht)) == partition_s
            pairs += 1
            candidate_pairs += len(cases)
            if not all(singleton):
                continue
            enc = {row:encode(row,s,t) for row in set(gs)}
            dec = {}
            for case, a, b, label in zip(cases,gs,gt,labels):
                token = enc[a]
                key = b,label,token
                if key not in dec:
                    dec[key] = decode(b,t,label,token)
                assert dec[key] == case[:2]
            assert len(set(enc.values())) == alphabet(n,t)
            coded += len(cases)
    return dict(N=n,classes=len(cases),sampled_times=sorted(times),input_frames=history_frames,
                time_pairs=pairs,input_time_pairs=candidate_pairs,encoder_decoder_round_trips=coded)


def long_prefixes():
    count = groups = 0
    for m in range(2,8):
        for b in range(5):
            n = 44+32*(m-1)+2*b+31
            ys = list(combinations_with_replacement(range(b+1),m))
            deadlines = [tuple(base(i)+2*v for i,v in enumerate(y,1)) for y in ys]
            times = {30,*[u+delta for seq in deadlines for u in seq for delta in (-1,0,1,2)]}
            first = [None]*len(ys)
            for s in sorted(times):
                keys = [(y[0], tuple(v for v,T in zip(y,dt) if T>s)) for y,dt in zip(ys,deadlines)]
                weights = Counter(keys)
                for i,key in enumerate(keys):
                    if weights[key]>1 and first[i] is None:
                        first[i]=s
                groups += len(weights)
            assert first == [first_loss(n,y) for y in ys]
            for r in range(m):
                tails = list(combinations_with_replacement(range(b+1),r))
                assert sorted(map(rank_tail,tails)) == list(range(len(tails)))
                assert all(unrank_tail(rank_tail(tail),r,b)==tail for tail in tails)
            count += len(ys)
    return dict(schedules=count,history_suffix_groups=groups)


def adjacency_controls():
    checked = 0
    for word,gaps in [((1,2,4),(44,32)),((1,2,4),(44,34)),((1,2,4),(48,36))]:
        rows = np.array([start(120,word,gaps)],dtype=np.uint8)
        saved = {}
        for u in range(99):
            if u in (77,78,98):
                row = bytes(rows[0])
                full,_,_ = make(row)
                recovered = graph_decode(relabel(full,173+u))
                assert orbit(bytes(recovered))==orbit(row)
                saved[u] = recovered
                checked += 1
            if u < 98:
                rows=advance(rows)
        h=(gaps[0],False)
        assert decode(saved[98],98,h,encode(saved[77],77,98))==(word,gaps)
    return checked


def three_gap_control():
    # One final graph and one history with a nontrivial two-coordinate code.
    word = (1,2,4,1)
    cases = [(word,(44,32+2*b,32+2*(c-b))) for b in range(12) for c in range(b,12)]
    rows = np.array([start(161,w,g) for w,g in cases],dtype=np.uint8)
    samples = {}
    for t in range(141):
        if t in (77,140):
            samples[t] = [orbit(bytes(row)) for row in rows]
        if t < 140:
            rows = advance(rows)
    assert len(set(samples[140])) == 1
    tokens = [encode(g,77,140) for g in samples[77]]
    assert sorted(tokens) == list(range(alphabet(161,140))) == list(range(78))
    for row,token,case in zip(samples[140],tokens,cases):
        assert decode(row,140,(44,False),token)==case
    return dict(N=161,checkpoint=77,decoding_time=140,classes=len(cases),symbols=len(set(tokens)))


def compute():
    important={30,53,54,55,56,75,76,77,78,79,88,98}
    times120=set(range(30,107))
    timeline=[]
    rings=[analyze(120,times120,timeline)]
    for n in (76,77,108,109,110,141,147):
        late=2*((n-31)//2)+10
        times=important|{late,late+1,100,102}
        rings.append(analyze(n,times,timeline))
    summary=dict(rings=rings,long_prefixes=long_prefixes(),adjacency_graphs=adjacency_controls(),
                 three_gap_control=three_gap_control())
    out=io.StringIO()
    writer=csv.writer(out,lineterminator='\n')
    writer.writerow(('checkpoint','graphs','history_graph_pairs','unique_inputs','ambiguous_inputs','max_cell'))
    writer.writerows(timeline)
    return {'results.json':json.dumps(summary,indent=2)+'\n','checkpoint_120.csv':out.getvalue()}


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    for filename, data in compute().items():
        assert Path(__file__).with_name(filename).read_bytes()==data.encode(), filename
    print('PASS results.json and checkpoint_120.csv')
