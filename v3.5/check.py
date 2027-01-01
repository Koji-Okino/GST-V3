"""Reproduce graph checks, rank intervals, exact lists and two horizon CSVs.

Run with assertions enabled. --write-evidence creates the evidence files;
without it all regenerated UTF-8 bytes must match the supplied files.
"""
import csv
import io
import json
import sys
from collections import Counter, defaultdict
from itertools import combinations_with_replacement
from pathlib import Path

from checkpoint import base, snapshot
from finite_model import frames, inputs, orbit
from late_checkpoint import alphabet, encode as old_encode
from progressive import (candidate_classes, count, encode, full_alphabet,
                         full_bits, prefix_bits, rank_interval, rank_signature,
                         recover, unrank_signature)
from v30_graphs import decode as graph_decode, make, relabel
from v30_model import jump, start

ROOT = Path(__file__).resolve().parent


def csv_text(rows):
    out = io.StringIO()
    csv.writer(out, lineterminator='\n').writerows(rows)
    return out.getvalue()


def finite_control(n):
    cases = list(inputs(n))
    if n == 120:
        times = list(range(30, 99))
        pairs = [(s, t) for s in times for t in times if s <= t]
    elif n == 161:
        times = sorted({30, 77, 78} | set(range(90, 141)))
        pairs = [(90, t) for t in range(90, 141)]
        pairs += [(s, 140) for s in (30, 77, 78, 92, 118, 120, 130, 140)]
        pairs.sort()
    else:
        times = [30, 55, 76, 77, 78, 79, 80, 87, 88, 89, 97, 98, 99, 101, 108, 120]
        pairs = [(s, t) for s in times for t in times if s <= t]
    data = frames(n, cases, times)
    counters = Counter()
    timeline = []
    previous_s = None
    for s, t in pairs:
        gs = data[s][0]
        gt, histories, labels = data[t]
        if previous_s != s:
            streams = {a: encode(a, s) for a in set(gs)}
            descriptors = {a: snapshot(a, s) for a in streams}
            assert len(set(descriptors.values())) == len(descriptors)
            assert all(len(x) == full_bits(n, s) for x in streams.values())
            previous_s = s
            previous_length = -1
        length = prefix_bits(n, s, t)
        assert previous_length <= length <= full_bits(n, s)
        previous_length = length
        cards, ranks, actual = defaultdict(set), defaultdict(set), defaultdict(set)
        recovered, intervals = {}, {}
        for i, (a, b, h, label) in enumerate(zip(gs, gt, histories, labels)):
            bits = streams[a][:length]
            key = b, label, bits
            if key not in recovered:
                recovered[key] = recover(b, label, bits, s, t)
            assert recovered[key] == descriptors[a]
            if b not in intervals:
                intervals[b] = rank_interval(b, s, t)
            lo, width = intervals[b]
            rank = sum(bit << k for k, bit in enumerate(streams[a]))
            assert lo <= rank < lo + width <= lo + (1 << length)
            cards[b, h].add(a)
            ranks[b, label].add(rank)
            actual[a, b, label].add(cases[i][:2])
        empirical = max(map(len, cards.values()))
        assert empirical == alphabet(n, s, t)
        assert (empirical - 1).bit_length() == length
        if length:
            cell = max(cards.values(), key=len)
            shortened = {streams[a][:length - 1] for a in cell}
            assert len(shortened) < len(cell)
            counters['one_bit_short_collisions'] += 1
        for (b, label), observed in ranks.items():
            if label is not None and label[0] == 44:
                lo, width = intervals[b]
                assert observed == set(range(lo, lo + width))
                counters['zero_first_coordinate_intervals'] += 1
        exact = (n == 120 and t == 98) or (n == 161 and s == 90 and t == 140)
        if exact:
            for (a, b, label), expected in actual.items():
                desc = recovered[b, label, streams[a][:length]]
                assert set(candidate_classes(n, s, desc, label)) == expected
                counters['exact_candidate_lists'] += 1
        if (n, s) in ((120, 78), (161, 90)):
            timeline.append((t, empirical, length, full_bits(n, s)))
        counters['time_pairs'] += 1
        counters['input_time_pairs'] += len(cases)
    return dict(N=n, classes=len(cases), sampled_frame_times=times,
                checkpoint_final_pairs=pairs, **counters), timeline


def project(values, s):
    return tuple(y if base(i) + 2 * y > s else None
                 for i, y in enumerate(values, 2))


def algebra_control():
    totals = Counter()
    for m in range(2, 9):
        for cap in range(6):
            tuples = list(combinations_with_replacement(range(cap + 1), m - 1))
            totals['weak_tuples'] += len(tuples)
            times = {30} | {base(i) + 2 * v + delta for i in range(2, m + 1)
                            for v in range(cap + 1) for delta in (-1, 0, 1)}
            for s in sorted(times):
                sigs = {project(y, s) for y in tuples}
                ordered = sorted(sigs, key=lambda x: tuple(-1 if v is None else v
                                                          for v in x[::-1]))
                assert len(ordered) == count(m, cap, s)
                for expected, sig in enumerate(ordered):
                    observed = rank_signature((None,) + sig, s)
                    assert observed == expected
                    assert unrank_signature(m, cap, s, observed) == sig
                    totals['rank_round_trips'] += 1
                totals['codebooks'] += 1
                for t in sorted({s, s + 1, s + 22, max(s, base(m) + 2 * cap)}):
                    groups = defaultdict(set)
                    for y in tuples:
                        groups[project(y, t)].add(rank_signature((None,) + project(y, s), s))
                    for final, ranks in groups.items():
                        j = final.count(None) + 1
                        lo = sum(count(i, value - 1, s) for i, value in enumerate(final, 2)
                                 if value is not None)
                        if j < 2:
                            width = 1
                        else:
                            top = final[j - 1] if j < m else cap
                            c = min(top, (t - base(j)) // 2)
                            width = count(j, c, s)
                        assert ranks == set(range(lo, lo + width))
                        totals['projected_intervals'] += 1
    return dict(totals)


def counterexample():
    word = (1, 2, 4, 1)
    gaps_list = ((44, 32, 52), (44, 50, 34))
    saved, final, rows = [], [], []
    for gaps in gaps_list:
        initial = start(161, word, gaps)
        a, b = jump(initial, 90), jump(initial, 94)
        stream = encode(a, 90)
        old = old_encode(a, 90, 140)
        rows.append(dict(gaps=gaps, rank=sum(v << i for i, v in enumerate(stream)),
                         stream=''.join(map(str, stream)), prefix=''.join(map(str, stream[:2])),
                         old_horizon_140_symbol=old, old_two_low_bits=old % 4))
        saved.append(snapshot(a, 90))
        final.append(orbit(bytes(b)))
        assert recover(b, (44, False), stream[:2], 90, 94) == saved[-1]
    assert final[0] == final[1] and saved[0] != saved[1]
    assert rows[0]['old_two_low_bits'] == rows[1]['old_two_low_bits']
    assert rows[0]['prefix'] != rows[1]['prefix']
    return dict(N=161, s=90, t=94, history=[44, False],
                rank_interval=rank_interval(final[0], 90, 94), rows=rows)


def adjacency_control():
    controls = [(120, (1, 2, 4), gaps, (77, 78, 80, 88, 98))
                for gaps in ((44, 32), (44, 34), (44, 36))]
    controls += [(161, (1, 2, 4, 1), gaps, (90, 94, 140))
                 for gaps in ((44, 32, 52), (44, 50, 34))]
    graphs = decodings = 0
    for n, word, gaps, times in controls:
        seed = start(n, word, gaps)
        raw = {}
        for time in times:
            row = jump(seed, time)
            adjacency, _, _ = make(row)
            decoded = graph_decode(relabel(adjacency, 735 + time))
            assert orbit(bytes(decoded)) == orbit(bytes(row))
            raw[time] = decoded
            graphs += 1
        for s in times:
            stream = encode(raw[s], s)
            for t in times:
                if t >= s:
                    desc = recover(raw[t], (44, False), stream[:prefix_bits(n, s, t)], s, t)
                    assert desc == snapshot(raw[s], s)
                    decodings += 1
    return dict(graphs=graphs, prefix_decodings=decodings)


def compute():
    rings, timelines = [], {}
    for n in (76, 108, 109, 120, 141, 147, 161):
        print('Checking complete input family N =', n, flush=True)
        result, timeline = finite_control(n)
        rings.append(result)
        if timeline:
            timelines[f'horizons_{n}.csv'] = csv_text([
                ('t', 'optimal_symbols', 'prefix_bits', 'full_record_bits'), *timeline])
    print('Checking algebra, truncation counterexample and full adjacency graphs', flush=True)
    results = dict(rings=rings, algebra=algebra_control(),
                   old_code_counterexample=counterexample(), adjacency=adjacency_control())
    return {'results.json': json.dumps(results, indent=2) + '\n', **timelines}


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Use enabled assertions')
    if sys.argv[1:] not in ([], ['--write-evidence']):
        raise SystemExit('Usage: python -B check.py [--write-evidence]')
    outputs = compute()
    for name, text in outputs.items():
        data = text.encode('utf-8')
        if sys.argv[1:]:
            (ROOT / name).write_bytes(data)
        elif (ROOT / name).read_bytes() != data:
            raise AssertionError(name)
    print(('WROTE' if sys.argv[1:] else 'PASS'), ', '.join(outputs))
