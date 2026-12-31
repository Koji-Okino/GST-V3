"""Optional independent check of the capacity join, given core.alloptions.
Run with the code directory on PYTHONPATH and assignments.tsv as argument.
The comparison covers the four assignment columns, before all cone tests.
"""
import csv
import sys
from collections import Counter
from core import alloptions, flags

letters = 'ABFHIJLNOQZPSWV'
capacity = tuple(2 if y in 'FHIJLNO' else 1 for y in letters)

def vector(option):
    first, extra = option
    return tuple(int(y in first) + int(y in extra) for y in letters)

def encode(v):
    return ''.join(y + ('2' if m == 2 else '') for y, m in zip(letters, v) if m) or '-'

def join(G, K, M):
    # Index M by the entries that fit each possible remaining degree.
    fits = [{d: {i for i, v in enumerate(M) if v[j] <= d}
             for d in range(limit + 1)} for j, limit in enumerate(capacity)]
    for g in G:
        for k in K:
            left = [d - a - b for d, a, b in zip(capacity, g, k)]
            if min(left) < 0:
                continue
            ids = set.intersection(*(fits[j][d] for j, d in enumerate(left)))
            for i in ids:
                yield g, k, M[i]

def check(path):
    options = [alloptions(p) for p in 'GKM']
    assert len(flags) == 834 and all(len(o) == len(flags) for o in options)
    actual = Counter()
    for f, *slots in zip(flags, *options):
        name = '/'.join(','.join(str(i+1) for i in range(11) if mask & (1 << i))
                        for mask in f) or '-'
        groups = [list(map(vector, slot)) for slot in slots]
        assert all(len(group) == len(set(group)) for group in groups)
        for g, k, m in join(*groups):
            assert all(a+b+c <= d for a,b,c,d in zip(g,k,m,capacity))
            actual[name, encode(g), encode(k), encode(m)] += 1
    with open(path, newline='', encoding='ascii') as src:
        reader = csv.reader(src, delimiter='\t')
        assert next(reader) == ['flag','G','K','M','rays','test']
        expected = Counter(tuple(row[:4]) for row in reader)
    assert actual == expected, (actual-expected, expected-actual)
    nf = len({w[0] for w in actual})
    assert nf == 147 and len(actual) == sum(actual.values()) == 4588
    print('Flags checked', len(flags), 'with assignments', nf)
    print('Matching assignment keys', len(actual), 'duplicates', sum(actual.values())-len(actual))

if __name__ == '__main__':
    check(sys.argv[1])
