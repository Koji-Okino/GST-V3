"""Finite data and local requirements for GST v3.15. All IDs start at zero."""
import csv
import hashlib
import json
from itertools import combinations
from pathlib import Path
import resource
import sys

LIMIT = 27_500_000_000
resource.setrlimit(resource.RLIMIT_AS, (LIMIT, LIMIT))
if not __debug__:
    raise RuntimeError('Assertions must be enabled')
ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / 'previous'))
from model import I, J, U, F, M, BASE, H, ALL, CELLS, TRIPLES, probes
from family import violations

def load(name):
    return json.loads((ROOT / name).read_text(encoding='utf-8'))

def sha(b):
    return hashlib.sha256(b).hexdigest()

def dump(obj):
    return (json.dumps(obj, sort_keys=True, indent=2) + '\n').encode()

def check(name, obj):
    if sys.argv[1:] not in ([], ['--write']):
        raise SystemExit('Use [--write]')
    dest = ROOT / name
    if sys.argv[1:]:
        dest.write_bytes(dump(obj))
    assert dest.read_bytes() == dump(obj), name
    print('PASS', name, flush=True)

ROWS = load('data/records.json')
V = [frozenset(r['removed']) for r in ROWS]
LISTS = load('data/lists.json')
EXCLUDED = load('data/excluded.json')
TESTS = [frozenset(s) for s in load('data/tests.json')]
Q = probes()
Z = U - BASE
SLOTS = {'J'+str(i): U-{i} for i in (11,12,13,79,96)}
SLOTS.update({
    'J61a': (U - {61,3,64,78,109}) | {33},
    'J61b': (U - {61,16,64,78,109}) | {33},
    'J61c': U - {61,64,78,109},
    'J62a': (U - {62,3,16,18,101,110}) | {34},
    'J62b': (U - {62,64,78,109}) | {34},
    'J62c': U - {62},
})
SLOTS.update({'Q'+str(i): q for i, q in enumerate(Q)})

def obligations():
    # A counterexample to a list must solve its required cells and
    # at least one cell of every listed violation set.
    for k in (61,62):
        for i, side in enumerate(EXCLUDED[str(k)]):
            yield 'E%d.%d' % (k, i), (U-{k}-set(side)) | {k-28}, []
    for name, req in SLOTS.items():
        yield name, req, [V[j] for j in LISTS[name]]

def groups():
    out = {}
    for name, ids in LISTS.items():
        if name.startswith('Q') and int(name[1:]) >= 23:
            continue
        if name in ('J11','J12','J13','J79','J96'):
            allowed = {int(name[1:])}
        elif name in ('Q4','Q10'):
            allowed = H[int(name[1:])]
        else:
            out[name] = [(i,) for i in ids]
            continue
        out[name] = [(i,j) for i,j in combinations(ids,2) if V[i] & V[j] <= allowed]
    for k, triple in enumerate(TRIPLES):
        ids = sorted({j for i in triple for j in LISTS['Q'+str(i)]})
        out['T'+str(k)] = [(i,j) for i,j in combinations(ids,2)
                            if all(V[i].isdisjoint(Q[h]) or V[j].isdisjoint(Q[h])
                                   for h in triple)]
    return out
