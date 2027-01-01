"""Generate both one-exception tables; default mode compares existing bytes."""
import json
import resource
import sys
from collections import defaultdict
from pathlib import Path
from cells import hidden_problem
from prefix_search import search

resource.setrlimit(resource.RLIMIT_AS, (27_500_000_000, 27_500_000_000))
ROOT = Path(__file__).resolve().parent


def make_evidence():
    saved, records = hidden_problem(3, 8, 62)
    exceptional = tuple(i for i, (_, a, b) in enumerate(saved) if 2 <= a <= b <= 6)
    assert len(exceptional) == 15
    constraints = [vertices for vertices, *_ in records if vertices != exceptional]
    assert len(saved) == 45 and len(records) == 140 and len(constraints) == 139
    labels, stats, _ = search(45, constraints)
    assert labels is not None
    six = [labels.get(v, 0) for v in range(45)]

    low = json.loads((ROOT / 'v39_short_reads.json').read_text())['low_labels']
    classes = defaultdict(list)
    for v, value in enumerate(low):
        classes[value].append(v)
    large = [set(vertices) for vertices, *_ in records if len(vertices) == 36]
    seven = [None] * 45
    splits = []
    for value, vertices in sorted(classes.items()):
        choices = []
        for pattern in range(1 << len(vertices)):
            colors = [(pattern >> j) & 1 for j in range(len(vertices))]
            if colors[0]:
                continue
            if any(colors[a] == colors[b]
                   for a in range(len(vertices)) for b in range(a + 1, len(vertices))
                   if any(vertices[a] in cell and vertices[b] in cell for cell in large)):
                continue
            occupancy = max(colors.count(0), colors.count(1))
            if occupancy <= 2:
                choices.append((occupancy, pattern, colors))
        assert choices
        _, pattern, colors = min(choices)
        ranks = [0, 0]
        for v, color in zip(vertices, colors):
            seven[v] = value + 32 * color + 64 * ranks[color]
            ranks[color] += 1
        splits.append(dict(prefix=value, vertices=vertices, sixth_bit_pattern=pattern))

    def profile(labels):
        rows = []
        for vertices, time, d, final in records:
            beta = (len(vertices) - 1).bit_length()
            read = next(k for k in range(8)
                        if len({labels[v] % (1 << k) for v in vertices}) == len(vertices))
            rows.append(dict(vertices=vertices, time=time, d=d, final=final,
                             cardinality=len(vertices), lower_bits=beta, read_bits=read))
        return rows

    six_profile, seven_profile = profile(six), profile(seven)
    assert [(r['cardinality'], r['lower_bits'], r['read_bits']) for r in six_profile
            if r['read_bits'] > r['lower_bits']] == [(15, 4, 5)]
    assert [(r['cardinality'], r['lower_bits'], r['read_bits']) for r in seven_profile
            if r['read_bits'] > r['lower_bits']] == [(45, 6, 7)]
    return dict(storage=62, odd_storage_partner=63, dimension=3, cap=8,
                saved=saved, cells=140, short_cells=137,
                six=dict(record_bits=6, labels=six, profile=six_profile,
                         search_statistics=stats),
                seven=dict(record_bits=7, labels=seven, profile=seven_profile,
                           five_bit_labels=low, prefix_splits=splits))


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    if sys.argv[1:] not in ([], ['--write-evidence']):
        raise SystemExit('Use [--write-evidence]')
    data = (json.dumps(make_evidence(), indent=2) + '\n').encode()
    target = ROOT / 'one_cell.json'
    if sys.argv[1:]:
        target.write_bytes(data)
    else:
        assert target.read_bytes() == data
    print(('WROTE' if sys.argv[1:] else 'PASS'), target.name)
