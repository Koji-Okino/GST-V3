"""Degree 32. Six small triangle systems and a preliminary interpolation cut."""
import limit
from collections import Counter
from itertools import combinations, permutations, product
from math import comb
from pathlib import Path

V = frozenset(range(1, 6))
pairs = [frozenset(s) for s in combinations(sorted(V), 2)]
graphs = {'I': [12, 13, 14, 15], 'III': [12, 12, 13, 13], 'IV': [12, 12, 34, 34]}
def budget(w, ell, rows):
    q, rem = divmod(rows-ell, 4)
    return w*(w+1)-ell*w+comb(ell, 2)-(4-rem)*comb(q, 2)-rem*comb(q+1, 2)

def options(name, signs):
    e = Counter(frozenset(divmod(u, 10)) for u in graphs[name])
    w = {s: 5+sum(n for k,n in e.items() if k&s)//2 for s in pairs}
    for frame in permutations([i for i in sorted(V) if signs[i-1]=='1'], 3):
        ell = {s: 1+int(frame[-1] in s) for s in pairs}
        L = {s: budget(w[s], ell[s], min(2*w[s]+1, 14)) for s in pairs}
        B = {s: L[s]+(min(L[t] for t in pairs if not t&s and w[t]<7)-1
                       if w[s]==7 else 0) for s in pairs}
        costs = []
        for i,j in combinations(range(1,5), 2):
            T = frozenset((i,j,5))
            columns = sum(1+e[s] for s in pairs if s<=T)
            rows = 33-4-w[V-T]
            assert (rows, columns) in {(22, 3), (23, 5)}
            cost = 0
            for s in pairs:
                if s<=T:
                    z, = T-s
                    a = 2-int(z in frame)+B[s]+sum(B[frozenset((z,k))] for k in V-T)
                    cost += (1+e[s])*a
                    assert 2+w[s]+sum(w[frozenset((z,k))] for k in V-T)+e[s]==rows-1
            costs.append(cost)
        M = max(costs)
        for s in pairs:
            if w[s]==min(w.values()):
                r = 13-2*w[s]
                assert r in (1, 3) and 6-len(set(frame)-s) >= r
                d = budget(w[s], ell[s], 2*w[s]+2)
                yield (d**r*M**(7-r), frame, ''.join(map(str,sorted(s))), r, d, M, tuple(costs))

def representatives(name):
    """Partition the admissible positive-degree vectors as in [1, Theorem 3]."""
    edges = Counter(tuple(divmod(k, 10)) for k in graphs[name])
    group = [p for p in permutations(sorted(V))
             if Counter(tuple(sorted((p[i-1], p[j-1]))) for i,j in edges.elements()) == edges]
    assert len(group) == {'I':24, 'III':4, 'IV':8}[name]
    admissible = set()
    for z in product('012', repeat=5):
        for s in pairs:
            w = 5 + sum(k for e,k in edges.items() if s.intersection(e))//2
            h = sum(int(z[i-1]) for i in s)
            if 2*max(h,4-h) > w:
                break
        else:
            admissible.add(''.join(z))
    assert len(admissible) == {'I':31, 'III':15, 'IV':31}[name]
    groups = {}
    while admissible:
        z = min(admissible)
        opposite = ''.join(str(2-int(k)) for k in z)
        orbit = {''.join(y[i-1] for i in p) for y in (z,opposite) for p in group}
        assert orbit <= admissible
        # The inherited row uses the smallest vector with positive total at least five.
        key = min(t for t in orbit if sum(map(int,t)) >= 5)
        groups[key] = orbit
        admissible -= orbit
    return groups


def table():
    source = Path(__file__).resolve().parents[1]/'results'/'charts170.tsv'
    data = [tuple(line.split()[:2]) for line in source.read_text('ascii').splitlines()[1:]]
    groups = {(g,k):orbit for g in graphs for k,orbit in representatives(g).items()}
    assert len(data) == len(groups) == 17 and set(data) == set(groups)
    rows = ['graph\tsource_positive\tpositive\tzero\tone\tinfinity\tpair\tr\td\tM\t125\t135\t145\t235\t245\t345\tbound']
    totals, original, maxima = Counter(), Counter(), Counter()
    changes = []
    for name, source_z in data:
        # Cost depends on the mixed labels alone. Simultaneous reversal preserves them.
        choices = {z:min(options(name,z)) for z in groups[name,source_z]}
        original[name] += choices[source_z][0]
        swap = source_z[:3]+source_z[4]+source_z[3]
        z = min(choices, key=lambda t: (choices[t][0], t != source_z, t != swap, t))
        number, frame, s, r, d, M, costs = choices[z]
        if z != source_z:
            assert number < choices[source_z][0]
            assert name == 'I' and z == source_z[:3]+source_z[4]+source_z[3]
            changes.append((source_z,z))
        rows.append('\t'.join(map(str, (name,source_z,z,*frame,s,r,d,M,*costs,number))))
        totals[name] += number
        maxima[name] = max(maxima[name],M)
    assert changes == [('01112','01121'),('10112','10121'),('11112','11121')]
    assert sum(original.values()) == 3424501078248910763
    assert [maxima[g] for g in graphs] == [533,522,479]
    assert sum(totals.values()) == 3364911391995496947
    print('Triangle shapes 22 x 3 and 23 x 5')
    print('17 orbits, 77 signed vectors. Sum before relabelling',sum(original.values()))
    for a,b in changes:
        print('I',a,'->',b)
    print('Maximum M by graph', *(maxima[g] for g in graphs))
    print('Triangle bounds by graph', *(totals[g] for g in graphs))
    print('Sum',sum(totals.values()))
    return '\n'.join(rows)+'\n'

if __name__=='__main__':
    ref = Path(__file__).resolve().parents[1]/'results'/'local171.tsv'
    assert table().encode('ascii') == ref.read_bytes()
