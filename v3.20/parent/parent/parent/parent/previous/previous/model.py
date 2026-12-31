"""GST v3.14. File formats, cell order and proof obligations."""
import resource
resource.setrlimit(resource.RLIMIT_AS, (27_500_000_000, 27_500_000_000))
import csv, json, sys
from pathlib import Path
from itertools import combinations, product
from family import family, violations

if not __debug__:
    raise RuntimeError("Run with assertions enabled")
ROOT = Path(__file__).resolve().parent
ALL = set(range(140))
STATES, CELLS, NAMES = family()
assert len(STATES) == 45 and len(CELLS) == 140 and len(CELLS[139]) == 45


def read(path):
    return json.loads((ROOT / path).read_text(encoding="utf-8"))


def compare(path, obj):
    if sys.argv[1:] not in ([], ["--write-evidence"]):
        raise SystemExit("Use [--write-evidence]")
    path = ROOT / path
    payload = (json.dumps(obj, sort_keys=True, indent=2) + "\n").encode()
    if sys.argv[1:]:
        path.write_bytes(payload)
    else:
        assert path.read_bytes() == payload, path
    print("WROTE" if sys.argv[1:] else "PASS", path.name)


def checked(row):
    v, b, bad = row["labels"], row["bits"], row["removed"]
    assert b in (6, 7) and type(b) is int
    assert violations(v, CELLS, b) == bad and bad
    return v, b, bad


def records(old=False):
    data = read("upstream/records72.json" if old else "evidence/records.json")
    assert len(data) == (72 if old else 66)
    ans = [checked(r) for r in data]
    assert [i for i, (_, b, _) in enumerate(ans) if b == 7] == [20]
    assert [x[2] for x in ans[:21]] == [[i] for i in sorted(I)]
    assert all(I.isdisjoint(bad) for _, _, bad in ans[21:])
    return ans


def ids(seq):
    result = list(map(int, seq.split()))
    assert result == sorted(set(result)) and set(result) <= ALL
    return set(result)


def catalogue():
    result = []
    with (ROOT / "upstream/catalogue.csv").open(encoding="utf-8", newline="") as f:
        for i, row in enumerate(csv.DictReader(f)):
            a = ids(row["arbitrary_length_ids"])
            assert len(a) == 38 and 139 in a and int(row["id"]) == i
            assert ids(row["six_bit_ids"]) == a - {139}
            assert ids(row["extension_ids"]) == a - I
            result.append(a)
    assert len(result) == len(set(map(frozenset, result))) == 204
    return result


I = {1,8,9,30,45,51,56,75,95,100,104,107,125,126,127,128,129,134,135,136,139}
F = catalogue()
M = set.intersection(*F)
U = set.union(*F)
K = M - I
assert I <= M and K == {11,12,13,38,61,62,66,79,96} and len(U) == 49
J = K - {38,66}
BASE = I | J
H = {4: {113,116}, 10: {2,15,101,110}}
TRIPLES = [(23,24,25), (26,27,28)]
GROUPS = [(i,) for i in range(23)] + TRIPLES
DROP = {42,43,50,52,58}


def probes():
    raw = read("evidence/probes.json")
    assert len(raw) == 29
    assert all(a == sorted(set(a)) and set(a) <= ALL - BASE for a in raw)
    return [BASE | set(a) for a in raw]


def targets():
    yield from F
    for k in (11,12,13,79,96):
        yield ALL - {k}
    for k, x in [(61,33), (62,34)]:
        yield (U - {k}) | {x}
    for h in H.values():
        yield ALL - h
    Q = probes()
    for left, right in combinations(GROUPS, 2):
        for i, j in product(left, right):
            yield Q[i] | Q[j]
    for group in TRIPLES:
        yield set.union(*(Q[i] for i in group))
