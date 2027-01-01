"""Verify tables at every integer horizon; no constructor, searcher or encoder."""
import csv
import hashlib
import json
import resource
from collections import Counter, defaultdict
from pathlib import Path
from v37_certificate import verify_instance

resource.setrlimit(resource.RLIMIT_AS, (27_500_000_000, 27_500_000_000))
ROOT = Path(__file__).resolve().parent


def reconstruct(storage):
    states = [(None, a, b) for a in range(9) for b in range(a, 9)]
    ids = {state: i for i, state in enumerate(states)}
    sets, witnesses = set(), []
    for time in range(storage, 116):
        for d in range(5):
            groups = defaultdict(set)
            for _, a, b in states:
                if a < d:
                    continue
                final = (None, None if time >= 76 + 2*a else a,
                         None if time >= 98 + 2*b else b)
                groups[final].add(ids[None, a, b])
            for final, vertices in groups.items():
                if len(vertices) > 1:
                    sets.add(frozenset(vertices))
                    witnesses.append((time, d, final, frozenset(vertices)))
    return states, sets, witnesses


def verify_tables(document):
    assert (document['storage'], document['odd_storage_partner'], document['dimension'],
            document['cap'], document['cells'], document['short_cells']) == (62, 63, 3, 8, 140, 137)
    states, cells, witnesses = reconstruct(62)
    assert document['saved'] == [list(s) for s in states]
    odd_states, odd_cells, odd_witnesses = reconstruct(63)
    assert odd_states == states and odd_cells == cells and len(cells) == 140
    assert sum(len(c) <= 32 for c in cells) == 137
    target = frozenset(i for i, (_, a, b) in enumerate(states) if 2 <= a <= b <= 6)
    results = {}
    for mode, length, expected in [('six', 6, target), ('seven', 7, frozenset(range(45)))]:
        record = document[mode];labels = record['labels']
        assert record['record_bits'] == length
        assert len(labels) == len(set(labels)) == 45
        assert all(isinstance(v, int) and 0 <= v < (1 << length) for v in labels)
        rows = record['profile']
        assert len(rows) == 140 and {frozenset(r['vertices']) for r in rows} == cells
        failed = []
        for row in rows:
            c = frozenset(row['vertices']);beta = (len(c)-1).bit_length()
            shortest = next(k for k in range(length+1)
                            if len({labels[v] % (1 << k) for v in c}) == len(c))
            assert (row['cardinality'], row['lower_bits'], row['read_bits']) == (len(c), beta, shortest)
            assert (row['time'], row['d'], tuple(row['final']), c) in witnesses
            if shortest != beta:
                assert c == expected and shortest == beta + 1
                failed.append(c)
        assert failed == [expected]
        exceptional_witnesses = [(t,d) for t,d,_,c in witnesses if c == expected]
        if mode == 'six':
            assert exceptional_witnesses == [(110,2),(111,2)]
        else:
            assert exceptional_witnesses == [(114,0),(115,0)]
            low = [v % 32 for v in labels]
            assert low == record['five_bit_labels']
            assert low == json.loads((ROOT/'v39_short_reads.json').read_text())['low_labels']
            assert Counter(Counter(low).values()) == {1:21, 2:9, 3:2}
            assert len({v % 64 for v in labels}) == 43
        for _, _, _, c in witnesses + odd_witnesses:
            beta = (len(c)-1).bit_length()
            read = beta + int(c == expected)
            assert len({labels[v] % (1 << read) for v in c}) == len(c)
        results[mode] = dict(record_bits=length, optimal_cells=139, exceptional_cells=1,
                             total_read_excess=1, maximum_read_excess=1,
                             exceptional_size=len(expected),
                             exceptional_witnesses_through_115=exceptional_witnesses,
                             integer_horizon_cell_checks=len(witnesses)+len(odd_witnesses))
    return results


def verify_all():
    result = dict(tables=verify_tables(json.loads((ROOT/'one_cell.json').read_text())),
                  obstruction=verify_instance(json.loads((ROOT/'obstruction62.json').read_text())))
    sources = list(csv.DictReader((ROOT/'SOURCES.csv').open()))
    for row in sources:
        assert hashlib.sha256((ROOT/row['member']).read_bytes()).hexdigest() == row['member_sha256']
    assert len(sources) == 13
    result['source_hashes_checked'] = len(sources)
    return result


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    print('PASS', json.dumps(verify_all(), sort_keys=True))
