"""Lower bounds for the six traces by projection, without a cut potential.

Every move is either a rewrite at one position or an exchange on one pair
of positions. A projection deleting the other steps preserves legality.
In the two-position projections substitutions are free. For a short visit
we relax its presence in the exchange searches, then require it separately
in the one-position calculation. The resulting sum is a lower bound.
"""
from check import paths, segments, rules, root, bfs, read
from pathlib import Path
from itertools import combinations
from collections import defaultdict
import io, os, subprocess, tempfile
if not __debug__: raise RuntimeError('Enable assertions')

data=read('data/height9.json')
book=rules({int(i):d for i,d in data['nonzero_digits'].items()})
factors={int(i):paths(*uv) for i,uv in data['varying_intervals'].items()}
A=6
order=[A,7,2,3]
assert set(order)==set(factors)
edges={i:segments(P,book) for i,P in factors.items()}
for i,E in edges.items():
    assert all(E[v,u]==(a,c,b) for (u,v),(a,b,c) in E.items())

def path_index(history,i):
    steps=[(a,b) for k,a,b in history if k==i]
    assert all(a[1]==b[0] for a,b in zip(steps,steps[1:]))
    return factors[i].index((steps[0][0],)+tuple(b for a,b in steps))

def single(i,initial,kind):
    start=path_index(initial,i)
    end=path_index(data['target'],i)
    short={j for j,p in enumerate(factors[i]) if i==A and len(p)==7}
    graph=defaultdict(set)
    for u,v in edges[i]:
        if kind=='long' and (u in short or v in short):continue
        for seen in (False,True):
            graph[u,seen].add((v,seen or v in short))
    return bfs((start,start in short),graph)[end,i==A and kind=='short']

def project(history,i,j):
    word=[k for k,_,_ in history if k in (i,j)]
    mask=sum((k==j)<<b for b,k in enumerate(word))
    return path_index(history,i),path_index(history,j),mask

jobs={}
cases=[]
for case in data['cases']:
    initial=case['initial']
    for kind in ('long','short'):
        local=[single(i,initial,kind) for i in order]
        ids=[]
        for i,j in combinations(order,2):
            minimum=7 if i==A and kind=='long' else 0
            key=(i,j,minimum,project(initial,i,j),project(data['target'],i,j))
            ids.append(jobs.setdefault(key,len(jobs)))
        cases.append((case,kind,local,ids))

buf=io.StringIO()
print(len(jobs),file=buf)
for i,j,minimum,src,dst in jobs:
    for k in (i,j):
        P=factors[k]
        print(len(P),*[len(p)-1 for p in P],len(edges[k]),file=buf)
        for (u,v),abc in edges[k].items():print(u,v,*abc,file=buf)
    print(minimum,*src,*dst,file=buf)
with tempfile.TemporaryDirectory() as tmp:
    binary=Path(tmp)/'swaps'
    subprocess.run([os.getenv('CXX','g++'),'-std=c++17','-O3',str(root/'validation/swaps.cpp'),'-o',binary],check=True)
    dist=list(map(int,subprocess.check_output([binary],input=buf.getvalue().encode()).split()))
assert len(dist)==len(jobs)
for case,kind,local,ids in cases:
    swaps=[dist[t] for t in ids]
    bound=sum(local)+sum(swaps)
    assert bound==len(case[kind])
    print('PASS a',case['a'],kind,'rewrites',local,'exchanges',swaps,'lower bound',bound)
print('PASS six matching lower bounds from single-position and pair projections')
