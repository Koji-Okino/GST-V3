"""Rebuild the critical graph from cell inclusion and scan every assignment.

This check does not import the diameter routines or the v3.20 programs.
"""
from collections import Counter, defaultdict
from pathlib import Path
from itertools import combinations, product
from io import StringIO
import sys, resource, json, subprocess, hashlib
resource.setrlimit(resource.RLIMIT_AS,(27_500_000_000,)*2)
if not __debug__: raise RuntimeError('Enable assertions')
root=Path(__file__).resolve().parents[1]
items=json.loads((root/'parent/data/vertices.json').read_bytes())
sets=[set(t['cells']) for t in items]
V=[i for i,v in enumerate(sets) if sets[302]<=v<=sets[383]]
down={v:[u for u in V if sets[u]<sets[v] and
         not any(sets[u]<sets[t]<sets[v] for t in V)] for v in V}
assert len(V)==56 and sum(map(len,down.values()))==126


def paths(w,u):
    if w==u:
        yield (w,)
    else:
        for t in down[w]:
            if sets[u]<=sets[t]:
                for tail in paths(t,u):
                    yield (w,)+tail


def ds(a):
    distances={a:0}
    todo=[a]
    for v in todo:
        for u in V:
            if (u in down[v] or v in down[u]) and u not in distances:
                distances[u]=distances[v]+1
                todo.append(u)
    return distances


def variants(w,u):
    interior={v for v in V if sets[u]<sets[v]<sets[w]}
    groups=[]
    while interior:
        queue=[min(interior)]
        interior.remove(queue[0])
        for x in queue:
            for y in list(interior):
                if sets[x]<sets[y] or sets[y]<sets[x]:
                    queue.append(y)
                    interior.remove(y)
        groups.append([p for p in paths(w,u) if p[1] in queue])
    if len(groups)<2: return []
    assert len(groups)==2
    return list(product(*groups))


def build():
    ps=list(paths(383,302))
    assert len(ps)==335 and ps==sorted(ps)
    # Compare all path pairs by the maximal common prefix and suffix.
    # A valid one-rule change crosses interior components, hence has no
    # shared internal vertex in the replaced block.
    book={(w,u):v for w in V for u in V if sets[u]<sets[w] and (v:=variants(w,u))}
    variable=sorted(k for k,m in book.items() if len(m)>1)
    d={p:[[] for _ in m] for p,m in book.items()}
    for i,j in combinations(range(len(ps)),2):
        a,b=ps[i],ps[j]
        left=next(t for t,(x,y) in enumerate(zip(a,b)) if x!=y)-1
        right=next(t for t,(x,y) in enumerate(zip(a[::-1],b[::-1])) if x!=y)-1
        key=a[left],a[-right-1]
        if key not in book: continue
        pair=a[left:len(a)-right],b[left:len(b)-right]
        for t,p in enumerate(book[key]):
            if pair==p or pair[::-1]==p:
                d[key][t].append((i,j))
    fixed=[edge for k,groups in d.items() if len(groups)==1 for edge in groups[0]]
    assert len(fixed)==750
    assert variable==[(364,302),(365,302),(372,303),(373,303),(378,304),(379,304),(382,305),(383,305)]
    assert [len(d[k]) for k in variable]==[2,9]*4
    assert all(all(v) for v in d.values())
    D={v:ds(v) for v in V}
    assert D[381][356]==7
    good=[(i,j) for i,j in combinations(range(len(ps)),2)
          if len(ps[i])==len(ps[j])==8 and max(D[x][y] for x in ps[i] for y in ps[j])==7]
    text=StringIO()
    def emit(a):
        print(len(a),file=text)
        for i,j in a:print(i,j,file=text)
    print(len(ps),len(variable),file=text)
    emit(fixed)
    for k in variable:
        print(len(d[k]),file=text)
        for opt in d[k]:emit(opt)
    emit(good)
    return text.getvalue().encode()


def main():
    source=build()
    data=subprocess.run([sys.argv[1]],input=source,stdout=subprocess.PIPE,check=True).stdout
    stats=Counter()
    ways=Counter()
    for i,(digits,line) in enumerate(zip(product(*([range(2),range(9)]*4)),data.splitlines(),strict=True)):
        j,r,n,m=map(int,line.split())
        assert j==i and r==16+int(len(set(digits[::2]))==1) and n==m>0
        stats[r]+=1
        ways[r,n]+=1
    assert stats=={16:91854,17:13122}
    out=root/'data/scan.txt'
    if '--write' in sys.argv:out.write_bytes(data)
    assert out.read_bytes()==data
    print('PASS all 104976 assignments from cell inclusion, diameter counts',sorted(stats.items()))
    print('PASS every diametral pair has two long paths and some cuts at Hasse distance seven')
    print('Diametral unordered pair multiplicities',sorted(ways.items()))
    print('Scan output SHA-256',hashlib.sha256(data).hexdigest())


if __name__=='__main__':
    main()
