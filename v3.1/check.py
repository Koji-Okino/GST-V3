"""Author-side v3.1 checks. NumPy required; run with assertions enabled.
Use --create only to create a previously absent results.json.
"""
import json
import sys
from pathlib import Path
from itertools import product
from collections import Counter, defaultdict
import numpy as np
from forecast import (upper, profiles, word_factor, initial_count,
                      future_count, suffix_count, history_classes,
                      remaining_values)
from observe import canonical_window, window, decode_ball, relabelled_ball, PERM
from v30_model import start, jump, remaining
from v30_graphs import make, certificate

assert __debug__, 'Assertions must be enabled'


def output_digit(w):
    old = w[2]
    result = old
    for lane in (1, 2, 4):
        count = old.bit_count() - bool(old & lane)
        count += sum(bool(w[i] & lane) for i in (0, 1, 3, 4))
        if 2 <= count <= 4:
            result ^= lane
    return result


LOOKUP = np.array([output_digit(w) for w in product(range(8), repeat=5)], dtype=np.uint8)


def step(a):
    key = np.roll(a, 2, axis=1).astype(np.uint16)
    for shift in (1, 0, -1, -2):
        key = key * 8 + np.roll(a, shift, axis=1)
    return LOOKUP[key]


def lane_words(n):
    for q in product((1, 2, 4), repeat=n):
        b = bytes(q)
        if b == min(b.translate(p) for p in PERM):
            yield q


def gap_vectors(count, budget, first=32):
    if count == 0:
        yield ()
        return
    for gap in range(first, budget - 32 * (count - 1) + 1, 2):
        for rest in gap_vectors(count - 1, budget - gap):
            yield (gap,) + rest


def inputs(N):
    yield (1,), ()
    for length in range(1, 2 + (upper(N) - 44) // 32):
        for D in gap_vectors(length, upper(N), first=44):
            for q in lane_words(length + 1):
                yield q, D


def global_key(a):
    b = bytes(a)
    def rotations(x):
        double = x + x
        return min(double[i:i + len(x)] for i in range(len(x)))
    return min(rotations(x.translate(p)) for x in (b, b[::-1]) for p in PERM)


def label(q, D, t=None):
    if not D or (t is not None and t < D[0] - 13):
        return None
    return D[0], q[0] == q[1]


def main_checks():
    N = 120
    I = list(inputs(N))
    assert len(I) == 187
    a = np.array([start(N, q, D) for q, D in I], dtype=np.uint8)
    histories = [b''] * len(I)
    saved, keys, counts = [], [], []
    groups = defaultdict(list)
    for j, (q, D) in enumerate(I):
        groups[label(q, D)].append(j)
    assert len(groups) == 47
    forecast_checks = 0
    frame_checks = 0
    for t in range(107):
        observed, predicted = defaultdict(list), defaultdict(list)
        for j, (q, D) in enumerate(I):
            view = canonical_window(window(a[j]))
            histories[j] += view
            observed[histories[j]].append(j)
            predicted[label(q, D, t)].append(j)
            if D:
                ref = start(N, q[:2], D[:1])
                assert view == canonical_window(window(jump(ref, t)))
            else:
                assert view == canonical_window(window(jump(start(N, (1,), ()), t)))
            frame_checks += 1
        assert {tuple(v) for v in observed.values()} == {tuple(v) for v in predicted.values()}
        if t >= 30:
            assert len(observed) == history_classes(N, t)
        K = [global_key(row) for row in a]
        for lab, ids in groups.items():
            if lab is not None and t >= lab[0] - 13:
                D, same = lab
                assert len({K[j] for j in ids}) == future_count(N, D, same, t)
                assert sorted({remaining(list(map(int, a[j]))) for j in ids}) == remaining_values(N, D, t)
                forecast_checks += 1
        saved.append(a.copy())
        keys.append(K)
        counts.append([t, len(observed), len(set(K))])
        a = step(a)
    for lab, ids in groups.items():
        if lab is not None:
            assert len(ids) == initial_count(N, *lab)
    assert sorted(Counter(label(q, D, 31) for q, D in I).values()) == [15, 22, 150]
    curve = [[t, future_count(N, 44, True, t), future_count(N, 44, False, t)]
             for t in range(31, 107)]
    fibres = [[lab[0], lab[1], len(ids)] for lab, ids in groups.items() if lab is not None]
    return dict(inputs=len(I), frames=len(I) * 107, canonicalizations=len(I) * 107,
                trace_frame_checks=frame_checks, future_count_checks=forecast_checks,
                history_partition_checks=107, history_counts=counts, infinite_fibres=fibres,
                branch_sizes_at_31=[150, 15, 22], first_gap_44_curve=curve,
                remaining_at_31=remaining_values(120, 44, 31)), I, saved


def extra_checks():
    runs = []
    comparisons = 0
    for N, D in [(76, 44), (77, 46), (108, 44), (120, 44), (140, 44),
                 (152, 46), (164, 50), (180, 44), (200, 44), (200, 80)]:
        candidates = [(0, ())]
        for p, B in profiles(N, D):
            candidates.extend((p, gaps) for gaps in gap_vectors(p, upper(N) - D))
        arrays = np.array([start(N, (1,) * (p + 2), (D,) + tail)
                           for p, tail in candidates], dtype=np.uint8)
        ids = {p: [j for j, (r, _) in enumerate(candidates) if r == p]
               for p in sorted({p for p, _ in candidates})}
        B_by_p = dict(profiles(N, D))
        end = upper(N) + 2
        nchecks = 0
        for t in range(end + 1):
            if t >= D - 13:
                views = arrays[:, np.arange(-17, 24) % N]
                assert np.all(views == views[0])
                for p, js in ids.items():
                    wanted = 1 if p == 0 else suffix_count(p, B_by_p[p], D, t)
                    assert len({bytes(arrays[j]) for j in js}) == wanted
                    comparisons += 1
                    nchecks += 1
            arrays = step(arrays)
        runs.append([N, D, len(candidates), end, nchecks])
    orbit_counts = []
    for p in range(7):
        words = list(lane_words(p + 2))
        observed = Counter(q[0] == q[1] for q in words)
        assert observed[True] == word_factor(p, True)
        assert observed[False] == word_factor(p, False)
        orbit_counts.append([p, observed[True], observed[False]])
    return dict(columns=['N', 'D', 'gap schedules', 'last update', 'count checks'],
                runs=runs, count_checks=comparisons, word_orbits=orbit_counts)


def graph_checks(I, saved):
    graphs = vertices = 0
    for j, (q, D) in enumerate(I):
        times = {0, 31, 106}
        if D:
            times.add(D[0] - 13)
        for t in sorted(times):
            row = list(map(int, saved[t][j]))
            g, roots, _ = make(row)
            b, r = relabelled_ball(g, roots[3], seed=10000 + 107 * j + t)
            assert canonical_window(decode_ball(b, r)) == canonical_window(window(row))
            graphs += 1
            vertices += len(b)
    rng = np.random.default_rng(310120)
    random_graphs = 0
    for N in (76, 120, 200):
        for _ in range(4):
            row = list(map(int, rng.integers(0, 8, size=N)))
            g, roots, _ = make(row)
            b, r = relabelled_ball(g, roots[3], seed=N + random_graphs)
            assert canonical_window(decode_ball(b, r)) == canonical_window(window(row))
            random_graphs += 1
            vertices += len(b)
    maps = 0
    for j, (q, D) in enumerate(I):
        if len(D) == 2 and D[0] == 44:
            for t in (31, 54, 75, 88):
                ref = jump(start(120, q[:2], D[:1]), t)
                row = list(map(int, saved[t][j]))
                ok, _, _ = certificate(ref, row, 31)
                assert ok
                maps += 1
    # Positive and negative controls with matching total visible bit counts.
    equal = jump(start(120, (1, 1), (44,)), 31)
    different = jump(start(120, (1, 2), (44,)), 31)
    assert sum(x.bit_count() for x in window(equal)) == sum(x.bit_count() for x in window(different))
    assert canonical_window(window(equal)) != canonical_window(window(different))
    # Readability boundary: relative column distance 20 versus 21.
    zero = [0] * 120
    decoded = []
    for c in (None, 23, 24):
        row = zero[:]
        if c is not None:
            row[c] = 1
        g, roots, _ = make(row)
        b, r = relabelled_ball(g, roots[3], seed=31415)
        decoded.append(canonical_window(decode_ball(b, r)))
        vertices += len(b)
    assert decoded[0] != decoded[1] and decoded[0] == decoded[2]
    boundary = zero[:]
    boundary[24] = 1
    assert certificate(zero, boundary, 31)[0]
    # Far-side violation of S <= 88 is visible already at update zero.
    ref = start(120, (1, 2), (44,))
    far = start(120, (1, 2, 4), (44, 46))
    assert canonical_window(window(ref)) != canonical_window(window(far))
    return dict(relabelled_trajectory_balls=graphs, random_array_balls=random_graphs,
                boundary_balls=3, decoded_vertices_with_multiplicity=vertices,
                positive_rooted_maps=maps + 1, equal_mass_distinct_view_control=True,
                readability_boundary_control=True, far_side_violation_control=True)


if __name__ == '__main__':
    main, inputs_main, saved_main = main_checks()
    print('Main checks passed', flush=True)
    extra = extra_checks()
    print('Extra checks passed', flush=True)
    graphs = graph_checks(inputs_main, saved_main)
    result = dict(main=main, extra=extra, graphs=graphs)
    target = Path(__file__).with_name('results.json')
    if sys.argv[1:] == ['--create']:
        with target.open('x', encoding='utf8') as f:
            json.dump(result, f, indent=2)
            f.write('\n')
    else:
        assert json.loads(target.read_text(encoding='utf8')) == result
    print('PASS', json.dumps({k: v for k, v in graphs.items()}), flush=True)
