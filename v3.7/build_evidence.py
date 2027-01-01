"""Regenerate finite witnesses and the impossibility certificate in memory.

Default mode compares exact bytes. --write-evidence creates the initial evidence.
No SAT/SMT solver or third-party package is used.
"""
import json
import resource
import sys
from pathlib import Path
from cells import hidden_problem, storage_representatives
from prefix_search import search
from verify_certificate import verify

resource.setrlimit(resource.RLIMIT_AS, (27_500_000_000, 27_500_000_000))
ROOT = Path(__file__).resolve().parent


def ordinary_coloring(n, cells, bits):
    adjacency = [set() for _ in range(n)]
    for vertices in cells:
        if len(vertices) <= 1 << bits:
            for a in vertices:
                adjacency[a].update(set(vertices) - {a})
    assigned = {}
    def visit():
        if len(assigned) == n:
            return dict(assigned)
        v = max((v for v in range(n) if v not in assigned),
                key=lambda v: (len({assigned[u] for u in adjacency[v] if u in assigned}),
                               len(adjacency[v]), -v))
        forbidden = {assigned[u] for u in adjacency[v] if u in assigned}
        for color in range(min(1 << bits, max(assigned.values(), default=-1)+2)):
            if color not in forbidden:
                assigned[v] = color
                result = visit()
                if result is not None:
                    return result
                del assigned[v]
        return None
    result = visit()
    assert result is not None
    return [result[v] for v in range(n)]


def compute():
    catalog = []
    for cap in range(7):
        for storage in storage_representatives(3, cap):
            saved, records = hidden_problem(3, cap, storage)
            cells = [record[0] for record in records]
            code, stats, _ = search(len(saved), cells)
            assert (code is None) == (cap == 6 and storage == 78)
            labels = None if code is None else [code.get(i, 0) for i in range(len(saved))]
            catalog.append(dict(cap=cap, storage=storage, vertices=len(saved),
                                cells=len(cells), labels=labels))
    saved, records = hidden_problem(3, 6, 78)
    records = [r for r in records if len(r[0]) <= 16]
    cells = [record[0] for record in records]
    answer, stats, proof = search(len(saved), cells)
    assert answer is None
    for node in proof.values():
        node.pop('parts', None)
    verification = verify(len(saved), cells, proof)
    certificate = dict(storage=78, dimension=3, cap=6, saved=saved,
                       cells=[dict(vertices=v, time=t, d=d, final=f)
                              for v, t, d, f in records],
                       proof=proof, verification=verification,
                       ordinary_colorings={str(b): ordinary_coloring(len(saved), cells, b)
                                           for b in range(1, 5)})
    # A second obstruction precedes loss of checkpoint-assisted initial recovery.
    extra_saved, extra_records = hidden_problem(3, 8, 66)
    extra_records = [r for r in extra_records if len(r[0]) <= 32]
    extra_cells = [r[0] for r in extra_records]
    extra_answer, _, extra_proof = search(len(extra_saved), extra_cells)
    assert extra_answer is None
    for node in extra_proof.values():
        node.pop('parts', None)
    extra = dict(storage=66, dimension=3, cap=8, saved=extra_saved,
                 cells=[dict(vertices=v, time=t, d=d, final=f)
                        for v, t, d, f in extra_records],
                 proof=extra_proof,
                 verification=verify(len(extra_saved), extra_cells, extra_proof))
    return {'catalog.json': catalog, 'obstruction.json': certificate,
            'obstruction_66.json': extra}


if __name__ == '__main__':
    if not __debug__:
        raise RuntimeError('Assertions must be enabled')
    if sys.argv[1:] not in ([], ['--write-evidence']):
        raise SystemExit('Usage: python -B build_evidence.py [--write-evidence]')
    outputs = compute()
    for name, obj in outputs.items():
        data = (json.dumps(obj, indent=2) + '\n').encode()
        if sys.argv[1:]:
            (ROOT / name).write_bytes(data)
        else:
            assert (ROOT / name).read_bytes() == data, name
    cert = outputs['obstruction.json']
    print(('WROTE' if sys.argv[1:] else 'PASS'), ', '.join(outputs))
    print('catalog cases:', len(outputs['catalog.json']))
    print('obstruction:', len(cert['saved']), 'vertices,', len(cert['cells']), 'cells')
    print('certificate verification:', cert['verification'])
