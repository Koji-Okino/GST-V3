"""Second replay of pair deletions, using integer row elimination and order intervals.

Shares v3.109 generation and single-column pruning. The pair tests rederive
the contact sets and scores from the coordinates. No floating-point tests.
"""
import limit
import csv, json
from hashlib import sha256
from collections import Counter
from itertools import combinations_with_replacement, product
from functools import cache
from heights import E, planes
from linear import ROOT, P, LINEAR, marks, rays, extend
from local import prune


@cache
def normal(p):
    # Enumerate one small integral row, checking the entire zero set.
    for a in product(range(-2, 3), repeat=4):
        if any(a) and ''.join(x for x in E if not sum(i*j for i,j in zip(a,E[x]))) == p:
            return a
    raise AssertionError(p)


def dimension(rows):
    basis = {}
    for v in rows:
        for k in range(4):
            if v[k]:
                if k not in basis:
                    basis[k] = v
                    break
                z = basis[k]
                v = tuple(z[k]*x - v[k]*y for x,y in zip(v,z))
    return len(basis)


def replay(V, ys, cs, quota, e, extra, stats, trail):
    V = sorted(V)
    tt = P + extra
    n, m, r = len(V), len(tt), len(ys)
    labels = ys + extra
    cap = dict(zip(ys,quota)) | dict.fromkeys(extra,1)
    assert all(dimension(E[x] for x in p) == 3 for p in tt)
    dim = [dimension(normal(p) for k,p in enumerate(tt) if mask >> k & 1)
           for mask in range(1 << m)]
    # d_j = E_1 - E_j. Each score stores one sign mask per sign.
    d, support, signs = [], [], []
    for v in V:
        a = (0,) + v[:4] + v[4+len(cs)*r:]
        assert len(a) == m
        d.append(a)
        sigma = max(a[:5])
        scores = [sigma-t for t in a[5:]]
        contacts = {x:set() for x in labels}
        for k,c in enumerate(cs):
            u = dict(zip(ys, v[4+k*r:4+(k+1)*r], strict=True))
            assert min(u.values()) >= 0
            for x,t in u.items():
                if t:
                    contacts[x].add(c)
            value = {p:sum(u.get(y,0) for y in p) for p in planes if c[0] not in p}
            D, = {value[p]-a[j] for j,p in enumerate(P) if p in value}
            scores.extend(sigma+D-t for t in value.values())
            for j,p in enumerate(extra,5):
                if p in value:
                    rho = D + a[j] - value[p]
                    assert rho >= 0
                    if rho:
                        contacts[p].add(c)
        assert all(len(contacts[x]) <= cap[x] for x in labels)
        support.append(contacts)
        signs.append(scores)
    def mask(where):
        return sum(1 << i for i,ok in enumerate(where) if ok)
    positive = [mask(a > 0 for a in col) for col in zip(*signs, strict=True)]
    deficits = [{s for s,a in zip(positive,row) if a < 0} for row in signs]
    hit = {c:{x:mask(c in s[x] for s in support) for x in labels} for c in cs}
    invalid = [[mask(a[q] > a[p] for a in d) for q in range(m)] for p in range(m)]
    lt = [[mask(t < a[p] for t in a) for p in range(m)] for a in d]
    shared = [[set(p) & set(q) for q in tt] for p in tt]
    def reason(i,j):
        pool = graph[i] & graph[j]
        if any(pool & s == 0 for s in deficits[i] | deficits[j]):
            return 'A'
        tests = []
        for p in range(m):
            weak = mask(pool & f == 0 for f in invalid[p]) ^ (1 << p)
            if dim[weak] < dim[weak | (1 << p)]:
                continue
            strong = weak & (lt[i][p] | lt[j][p])
            if dim[strong] == dim[strong | (1 << p)]:
                return 'strict'
            tests.append((p,strong,[q for q in range(m) if (weak ^ strong) >> q & 1]))
        if not tests:
            return None
        forced = {x:support[i][x] | support[j][x] for x in labels}
        for c in cs:
            lo = dict.fromkeys(E,0)
            lo[c[0]] = 1
            hi = lo.copy()
            hi[c[0]] += int(c[0] == 'F')
            for x in ys:
                mult = 1 + int(e and x == 'F')
                mandatory = int(c in forced[x])
                lo[x] += mult * mandatory
                if pool & hit[c][x]:
                    hi[x] += mult * (mandatory + cap[x] - len(forced[x]))
            L = [sum(map(lo.get,p)) for p in tt]
            H = [sum(map(hi.get,p)) for p in tt]
            for k,p in enumerate(extra,5):
                L[k] += int(c in forced[p])
                H[k] += int(not forced[p] if c[0] in p else bool(pool & hit[c][p]))
            for p,bits,possible in tests:
                for q in possible:
                    # Add back the widths of the common factors, which cancel.
                    if L[q] + sum(hi[x]-lo[x] for x in shared[p][q]) > H[p]:
                        bits |= 1 << q
                if dim[bits] == dim[bits | (1 << p)]:
                    return 'order'
        return None
    graph = [0]*n
    edges = []
    for i,j in combinations_with_replacement(range(n),2):
        if all(len(support[i][x] | support[j][x]) <= cap[x] for x in labels):
            graph[i] |= 1 << j
            graph[j] |= 1 << i
            edges.append((i,j))
    while True:
        keep = []
        for i,j in edges:
            why = reason(i,j) if graph[i] >> i & 1 and graph[j] >> j & 1 else 'lost'
            if why:
                graph[i] &= ~(1 << j)
                graph[j] &= ~(1 << i)
                stats[why] += 1
                trail.update(f"{i},{j},{why}\n".encode("ascii"))
            else:
                keep.append((i,j))
        if len(keep) == len(edges):
            return [V[i] for i,j in keep if i == j]
        edges = keep


def balance(V, ys, cs, extra, weights):
    # Expand into a single row acting on the native column coordinates.
    coeff = Counter()
    positive = 0
    for name,a in weights.items():
        assert type(a) is int and a
        if name in ys:
            assert a > 0
            positive += a
            coeff['M1.'+name] += a
        elif name in P[1:]:
            coeff[name] += a
            for x in ys:
                coeff['M1.'+x] += a * ((x in P[0]) - (x in name))
        else:
            c,x = name.split('.')
            assert x in ys and c in cs and c != 'M1'
            coeff[name] += a
            coeff['M1.'+x] -= a
    tags = P[1:] + tuple(c+'.'+x for c in cs for x in ys) + extra
    assert positive and set(coeff) <= set(tags)
    row = [coeff[t] for t in tags]
    assert V and all(sum(x*y for x,y in zip(row,v,strict=True)) <= 0 for v in V)


def main():
    routes = json.loads((ROOT/'data/routes.json').read_text('ascii'))
    base = csv.DictReader((ROOT/'results/remaining59.tsv').read_text('ascii').splitlines(),delimiter='\t')
    eps = {a['motion_ABFHIJLNO']:int(a['epsilon']) for a in base}
    checked = {}
    totals = Counter()
    words = total = 0
    for word,rec in sorted(routes.items()):
        if rec['pair_mode'] not in ('last','each'):
            continue
        e = eps[word]
        ys,cs,quota = marks(e,word)
        if rec['allmarks']:
            cs += tuple(x+'1' for x in 'AB' if x not in ys)
        ps = tuple(rec['planes'])
        assert len(ps) == len(set(ps)) and set(ps) <= set(LINEAR)
        V = rays(ys,cs,quota)
        counts = []
        for k in range(len(ps)+1):
            if k:
                V = extend(V,ys,cs,quota,ps[k-1],k-1)
            V = prune(e,ys,cs,quota,V,ps[:k],lambda *args:None)
            if k == len(ps) or rec['pair_mode'] == 'each':
                n = len(V)
                stats, trail = Counter(), sha256()
                V = replay(V,ys,cs,quota,e,ps[:k],stats,trail)
                totals.update(stats)
                digest = sha256()
                for v in sorted(V):
                    digest.update((','.join(str(z) for z in v)+'\n').encode('ascii'))
                checked[word,k] = [n,*[stats[key] for key in ('A','strict','order','lost')],
                                   n-len(V),len(V),digest.hexdigest(),trail.hexdigest()]
                counts.append(str(n)+'/'+str(len(V)))
        assert (n,len(V)) == (rec['columns'],rec['pairs'])
        balance(V,ys,cs,ps,rec['weights'])
        words += 1
        total += len(V)
        print(word,*counts,flush=True)
    assert (words,len(checked),total) == (15,35,1829)
    table = (ROOT/'results/stages.tsv').read_text('ascii').splitlines()
    fields = 'ordinary edge_A edge_strict edge_order edge_lost loop_losses final column_SHA256 edge_SHA256'.split()
    for row in csv.DictReader(table,delimiter='\t'):
        if row['pair'] == '1':
            key = row['word'],int(row['step'])
            assert list(map(str,checked.pop(key))) == [row[x] for x in fields], key
    assert not checked
    print('Pair replay: 15 classes, 35 stages, 1829 final columns.')
    print('All column and edge hashes agree. Deletions:', sorted(totals.items()))


if __name__ == '__main__':
    main()
