"""Author-side v3.6 reproduction. Assertions must remain enabled.

The default run compares regenerated JSON/CSV bytes without overwriting them.
--write-evidence is the explicit initial-generation mode.
"""
import csv
import io
import json
import os
import resource
import sys
from collections import Counter, defaultdict
from itertools import combinations_with_replacement
from pathlib import Path

LIMIT_BYTES = 27_500_000_000
resource.setrlimit(resource.RLIMIT_AS, (LIMIT_BYTES, LIMIT_BYTES))
for variable in ('OPENBLAS_NUM_THREADS', 'OMP_NUM_THREADS', 'MKL_NUM_THREADS'):
    os.environ[variable] = '1'

from adaptive import (candidate_classes, cell_info, encode, minimum_residue_bits,
                      normalized_rank, recover)
from checkpoint import base, budget, snapshot
from finite_model import frames, inputs, orbit
from progressive import count, full_bits, prefix_bits, rank_signature
from v30_graphs import decode as graph_decode, make, relabel
from v30_model import jump, start

ROOT = Path(__file__).resolve().parent
TIMES = (30, 53, 54, 55, 56, 76, 77, 78, 79, 90, 94, 98, 106, 108, 114, 118, 120, 130, 140)


def signature(y, s):
    return tuple(v if base(i) + 2 * v > s else None for i, v in enumerate(y, 1))


def finite_control(n):
    cases = list(inputs(n))
    data = frames(n, cases, TIMES)
    totals = Counter()
    for si, s in enumerate(TIMES):
        if n >= 149 and s in (30, 56, 90, 140):
            print('  storage s =', s, flush=True)
        gs = data[s][0]
        descriptors = {a: snapshot(a, s) for a in set(gs)}
        streams = {a: encode(a, s) for a in descriptors}
        ranks = {a: sum(bit << k for k, bit in enumerate(streams[a])) for a in streams}
        for t in TIMES[si:]:
            gt, histories, labels = data[t]
            groups = defaultdict(set)
            initial_sets = defaultdict(set)
            for i, (a, b, label) in enumerate(zip(gs, gt, labels)):
                groups[b, label].add(a)
                if (s, t) in ((55, 140), (56, 108), (90, 140)):
                    initial_sets[a, label].add(cases[i][:2])
            global_length = prefix_bits(n, s, t)
            max_card = max_read = 0
            for (b, label), cell in groups.items():
                info = cell_info(b, label, s, t)
                assert len(cell) == info['cardinality']
                assert info['lower_bits'] <= info['read_bits'] <= global_length <= full_bits(n, s)
                actual_ranks = {ranks[a] for a in cell}
                assert len(actual_ranks) == len(cell)
                lo, width = info['offset'], info['width']
                assert all(lo <= r < lo + width for r in actual_ranks)
                exact_guarantee = info['completed'] <= 1 or info['shift'] == info['d']
                if exact_guarantee:
                    assert actual_ranks == set(range(lo, lo + width))
                    assert info['read_bits'] == info['lower_bits']
                    totals['guaranteed_optimal_cells'] += 1
                    if info['read_bits']:
                        modulus = 1 << (info['read_bits'] - 1)
                        assert len({r % modulus for r in actual_ranks}) < len(cell)
                        totals['one_bit_short_collisions'] += 1
                if s <= 55:
                    assert exact_guarantee
                    totals['early_optimal_cells'] += 1
                if info['read_bits'] < global_length:
                    totals['cells_saving_bits'] += 1
                totals['saved_bits_over_cells'] += global_length - info['read_bits']
                totals['zero_bit_cells'] += info['read_bits'] == 0
                totals['cells'] += 1
                max_card = max(max_card, len(cell))
                max_read = max(max_read, info['read_bits'])
                for a in cell:
                    bits = streams[a]
                    assert recover(b, label, bits[:info['read_bits']], s, t) == descriptors[a]
                    assert recover(b, label, bits[:global_length], s, t, 'global') == descriptors[a]
                    if (s, t) in ((55, 140), (56, 108), (90, 140)):
                        actual = set(candidate_classes(n, s, descriptors[a], label))
                        assert actual == initial_sets[a, label]
                        totals['exact_candidate_lists'] += 1
                    totals['distinct_checkpoint_cell_decodings'] += 1
            assert (max_card - 1).bit_length() == global_length
            assert max_read == global_length
            totals['time_pairs'] += 1
            totals['input_time_pairs'] += len(cases)
    return dict(N=n, classes=len(cases), **totals)


def algebra_control():
    totals = Counter()
    for m in range(2, 8):
        for cap in range(7):
            times = sorted({30, 53, 54, 55, 56} |
                           {base(i) + 2 * v + e for i in range(1, m + 1)
                            for v in range(cap + 1) for e in (-1, 0, 1)})
            for d in range(cap + 1):
                tuples = list(combinations_with_replacement(range(d, cap + 1), m - 1))
                for s in times:
                    sigs = {signature((d,) + y, s) for y in tuples}
                    predicted = count(m, cap - d, s - 2 * d)
                    assert len(sigs) == predicted
                    shift = d if base(1) + 2 * d > s else 0
                    width = count(m, cap - shift, s - 2 * shift)
                    ranks = {normalized_rank(v, s) for v in sigs}
                    assert len(ranks) == predicted
                    assert all(0 <= r < width for r in ranks)
                    assert width <= count(m, cap, s)
                    if shift == d:
                        assert ranks == set(range(predicted))
                        assert minimum_residue_bits(ranks) == (predicted - 1).bit_length()
                        totals['exact_normalized_codebooks'] += 1
                    totals['conditioned_codebooks'] += 1
                    totals['signature_checks'] += len(sigs)
    return dict(totals)


def gap_control():
    rows = []
    for k in range(1, 129):
        d = (1 << k) - 1
        n, s, t = 141 + 2 * d, 30, 100 + 2 * d
        ys = ((d, d, d), (d, d, d + 1), (d, d + 1, d + 1))
        old = [rank_signature(y, s) for y in ys]
        new = [normalized_rank(y, s) for y in ys]
        a = d * (d + 3) // 2
        assert old == [a, a + (1 << k), a + (1 << k) + 1]
        assert new == [0, 1, 2]
        assert budget(n, 3) == d + 1
        assert count(3, 1, s - 2 * d) == 3
        assert minimum_residue_bits(old) == k + 1
        assert minimum_residue_bits(new) == 2
        rows.append(dict(k=k, N=n, d=d, s=s, t=t, old_ranks=old,
                         new_ranks=new, old_minimum_prefix=k+1, new_prefix=2))
    return rows


def boundary_control():
    n, s, t, d = 149, 56, 108, 1
    ys = [(d,) + tail for tail in combinations_with_replacement(range(1, 6), 2)]
    ranks = sorted({normalized_rank(signature(y, s), s) for y in ys})
    assert ranks == [2, 4, 5, 7, 8, 9, 11, 12, 13, 14, 16, 17, 18, 19, 20]
    assert minimum_residue_bits(ranks) == 5
    assert (len(ranks)-1).bit_length() == 4
    assert 2 % 16 == 18 % 16
    assert normalized_rank(signature((1, 1, 1), s), s) == 2
    assert normalized_rank(signature((1, 3, 5), s), s) == 18
    row = jump(start(n, (1, 2, 4, 1), (46, 32, 40)), t)
    info = cell_info(row, (46, False), s, t)
    assert info['cardinality'] == 15 and info['width'] == 21
    assert info['shift'] == 0 and info['read_bits'] == 5
    return dict(N=n, s=s, t=t, d=d, cardinality=15, lower_bits=4,
                enclosing_width=21, actual_minimum_prefix=5, ranks=ranks,
                colliding_four_bit_ranks=[2, 18])


def adjacency_control():
    cases = [(155, gaps, (30, 55, 56, 114, 134))
             for gaps in ((58, 32, 32), (58, 32, 34), (58, 34, 32))]
    cases += [(149, gaps, (56, 108, 128)) for gaps in ((46, 32, 32), (46, 36, 36))]
    graphs = decodings = 0
    for n, gaps, times in cases:
        initial = start(n, (1, 2, 4, 1), gaps)
        rows = {}
        for t in times:
            row = jump(initial, t)
            adjacency, _, _ = make(row)
            rows[t] = graph_decode(relabel(adjacency, 736 + t))
            assert orbit(bytes(rows[t])) == orbit(bytes(row))
            graphs += 1
        for s in times:
            bits = encode(rows[s], s)
            for t in times:
                if t < s:
                    continue
                label = (gaps[0], False) if t >= gaps[0] - 13 else None
                info = cell_info(rows[t], label, s, t)
                assert recover(rows[t], label, bits[:info['read_bits']], s, t) == snapshot(rows[s], s)
                decodings += 1
    return dict(graphs=graphs, adaptive_decodings=decodings)


def negative_controls():
    initial = start(155, (1, 2, 4, 1), (58, 32, 32))
    row_s, row_t = jump(initial, 30), jump(initial, 114)
    old_rank = rank_signature(snapshot(row_s, 30)[1], 30)
    wrong_bits = tuple((old_rank >> i) & 1 for i in range(2))
    caught = 0
    try:
        result = recover(row_t, (58, False), wrong_bits, 30, 114)
        caught += result != snapshot(row_s, 30)
    except ValueError:
        caught += 1
    assert caught == 1
    d = 1
    ranks = [normalized_rank(signature((d,) + x, 56), 56)
             for x in combinations_with_replacement(range(1, 6), 2)]
    assert len({r % 16 for r in ranks}) < len(set(ranks))
    # Mutate the visibility comparison from > to >= at the completion instant.
    initial = start(149, (1, 2, 4, 1), (46, 36, 36))
    correct = snapshot(jump(initial, 56), 56)
    mutant = tuple(v if base(i) + 2 * v >= 56 else None
                   for i, v in enumerate((1, 3, 5), 1))
    wrong_rank = normalized_rank(mutant, 56)
    wrong_bits = tuple((wrong_rank >> i) & 1 for i in range(5))
    observed = recover(jump(initial, 108), (46, False), wrong_bits, 56, 108)
    assert observed != correct
    return dict(unnormalized_encoder_rejected=caught,
                late_cardinality_length_collision=1, completion_boundary_detected=1)


def compute():
    rings = []
    for n in (76, 108, 120, 141, 147, 149, 155, 161):
        print('Checking complete initial family N =', n, flush=True)
        rings.append(finite_control(n))
    print('Checking translated codebooks, symbolic family and graph samples', flush=True)
    gaps = gap_control()
    results = dict(times=TIMES, rings=rings, algebra=algebra_control(),
                   unbounded_family=gaps, first_late_failure=boundary_control(),
                   adjacency=adjacency_control(), negative_controls=negative_controls())
    out = io.StringIO()
    writer = csv.writer(out, lineterminator='\n')
    writer.writerow(('k','N','d','s','t','old_minimum_prefix','new_prefix'))
    for row in gaps[:10]:
        writer.writerow([row[k] for k in ('k','N','d','s','t','old_minimum_prefix','new_prefix')])
    return {'results.json': json.dumps(results, indent=2) + '\n', 'three_candidate_gap.csv': out.getvalue()}


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    if sys.argv[1:] not in ([], ['--write-evidence']):
        raise SystemExit('Usage: python -B check.py [--write-evidence]')
    outputs = compute()
    for name, text in outputs.items():
        data = text.encode('utf-8')
        if sys.argv[1:]:
            (ROOT / name).write_bytes(data)
        else:
            assert (ROOT / name).read_bytes() == data, name
    print(('WROTE' if sys.argv[1:] else 'PASS'), ', '.join(outputs), flush=True)
