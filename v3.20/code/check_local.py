"""Alternate checks using Python sets, direct chain lists and intersections of interiors."""
from collections import Counter, defaultdict
from pathlib import Path
import json, resource
import sys

ROOT = Path(__file__).resolve().parents[1]
resource.setrlimit(resource.RLIMIT_AS, (27_500_000_000,)*2)
if not __debug__:
    raise RuntimeError("Enable assertions")


def read(path):
    return json.loads((ROOT/path).read_bytes())


def classes(groups):
    # Merge chains sharing an interior vertex.
    buckets = []
    for p in groups:
        cluster = {p}
        for b in buckets[:]:
            if any(set(q[1:-1]).intersection(p[1:-1]) for q in b):
                buckets.remove(b)
                cluster.update(b)
        buckets.append(cluster)
    return buckets


def main():
    states = [(a,b) for a in range(9) for b in range(a,9)]
    raw = set()
    for c in range(9):
        for d in range(min(c,4)+1):
            raw.add(tuple(i for i,(a,b) in enumerate(states) if d<=a<=b<=c))
            for t in range(c,9):
                raw.add(tuple(i for i,(a,b) in enumerate(states) if b==t and d<=a<=c))
    cells = sorted((c for c in raw if len(c)>1),key=lambda c:(len(c),c))
    assert len(cells) == 140
    data = read('data/vertices.json')
    sets = []
    for i,r in enumerate(data):
        labels = r['labels']
        assert r['id']==i and len(labels)==len(set(labels))==45 and all(0<=x<64 for x in labels)
        bad = {j for j,c in enumerate(cells)
               if len({labels[t]%(1<<(len(c)-1).bit_length()) for t in c})!=len(c)}
        assert sorted(bad)==r['cells']
        sets.append(frozenset(bad))
    assert len(sets)==len(set(sets))==593
    assert sets==sorted(sets,key=lambda w:sum(1<<i for i in w))
    # Compare the region to the earlier cap tables and the ordinary fixed choices.
    cap_rows = read('parent/parent/data/records.json')
    expected = {frozenset(t['failures']) for r in cap_rows for t in r['patterns']}
    dictionary = read('parent/parent/parent/parent/previous/data/records.json')
    for key in ('source_I_shortest','source_III_saturated_shortest'):
        expected.update(frozenset(r['failures']) for r in read('parent/examples/'+key+'.json')['records'])
    for template in read('parent/parent/parent/examples/templates.json'):
        expected.update(frozenset(dictionary[j[0]]['removed']) for j in template if len(j)==1)
    assert expected==set(sets)
    lower = [[j for j,u in enumerate(sets) if u<w] for w in sets]
    down = [[j for j in row if not any(sets[j]<sets[k] for k in row)] for row in lower]
    assert all(down[i]==r['covers'] for i,r in enumerate(data))
    # Each visited path is retained at its current endpoint, including singleton paths.
    chains = defaultdict(list)
    for w in range(len(sets)):
        stack = [(w,)]
        while stack:
            p = stack.pop()
            chains[w,p[-1]].append(p)
            stack.extend((*p,x) for x in down[p[-1]])
    spectra = []
    by_components = {}
    for (w,u),group in sorted(chains.items()):
        hist = Counter(len(p)-1 for p in group)
        assert len(hist)==max(hist)-min(hist)+1
        spectra.append([w,u,[hist[k] for k in range(max(hist)+1)]])
        if len(group)==1:
            continue
        # Disjoint set union on paths that share at least one interior vertex.
        parent = list(range(len(group)))
        def find(x):
            while x!=parent[x]:
                parent[x]=parent[parent[x]]
                x=parent[x]
            return x
        seen = {}
        for i,p in enumerate(group):
            for v in p[1:-1]:
                j = seen.setdefault(v,i)
                parent[find(i)] = find(j)
        if len({find(i) for i in range(len(group))})>1:
            by_components[w,u] = classes(group)
    assert spectra==read('data/intervals.json')
    book = read('data/bridges.json')
    assert len(book)==len(by_components)==len({(r['upper'],r['lower']) for r in book})
    rules = {}
    kinds = Counter()
    for row in book:
        w,u = row['upper'],row['lower']
        parts = by_components[w,u]
        assert len(parts)==2
        parts.sort(key=lambda b:min(x for p in b for x in p[1:-1]))
        interiors = [sorted({x for p in b for x in p[1:-1]}) for b in parts]
        assert interiors==row['components'] and [len(b) for b in parts]==row['chain_counts']
        a,b = map(tuple,row['sides'])
        assert a==min(parts[0]) and b==min(parts[1])
        assert max(len(a),len(b))<=5 and abs(len(a)-len(b))<=1
        assert a not in rules and b not in rules
        rules[a],rules[b] = b,a
        profile = []
        for group in parts:
            lengths = {len(p)-1 for p in group}
            assert len(lengths)==1
            profile.append((lengths.pop(),len(group)))
        size = 2+sum(map(len,interiors))
        assert size==row['size']
        kinds[size,tuple(sorted(profile))]+=1
    assert kinds=={(4,((2,1),(2,1))):748,(6,((2,1),(3,2))):5,
                   (7,((3,1),(3,2))):6,(8,((2,1),(3,4))):6,(14,((3,1),(4,9))):6}
    # Test the complete graph of canonical substitutions on every chain in every interval.
    edges = 0
    for group in chains.values():
        visited = {group[0]}
        pending = list(visited)
        for p in pending:
            for i in range(len(p)):
                for k in range(3,min(5,len(p)-i)+1):
                    a = p[i:i+k]
                    if a in rules:
                        q = p[:i]+rules[a]+p[i+k:]
                        edges += 1
                        if q not in visited:
                            pending.append(q)
                            visited.add(q)
        assert visited==set(group)
    assert edges%2==0
    print("PASS",len(data),"labels and",sum(map(len,down)),"local covers")
    print("PASS",len(chains),"closed intervals,",sum(map(len,chains.values())),
          "saturated paths,",edges//2,"undirected substitutions")
    print("PASS",len(book),"disconnected interiors and every canonical local rewrite graph")


if __name__ == '__main__':
    main()
