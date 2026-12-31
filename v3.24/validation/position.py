"""Reconstruct every seventh-position graph from the cell sets and rule sides.
Use a separate C++ distance check with one graph per assignment.
"""
from check import *
from itertools import combinations
import io,os,subprocess,tempfile
buf=io.StringIO()
def emit(*xs):print(*xs,file=buf)
def send(g):
    emit(len(g))
    for i,j in sorted(g):emit(i,j)
def graph(P,book):
    ed=segments(P,book)
    assert all((j,i) in ed for i,j in ed)
    return {(i,j) for i,j in ed if i<j}
scans=read('data/position7.json')
src=read('parent/data/sources.json')
assert src['II'][7]==src['III'][7]==383
cases={(a,b) for a in down[383]|{383} for b in down[a]|{a}
       if len({len(x) for x in paths(a,b)})>1}
assert len(cases)==len(scans)==15 and cases=={tuple(r['ends']) for r in scans}
emit(len(scans))
for r in scans:
    a,b=r['ends']
    P=paths(a,b);n=len(P);h=max(map(len,P))-1
    L=[int(len(p)==h+1) for p in P]
    assert (n,h,sum(L))==(r['n'],r['height'],r['long'])
    A=defaultdict(set)
    for p in P:
        for x,y in zip(p,p[1:]):A[x].add(y);A[y].add(x)
    D={x:bfs(x,A) for x in A}
    assert max(max(m.values()) for m in D.values())==h
    good={(i,j) for i,j in combinations(range(n),2) if L[i] and L[j] and
          max(D[x][y] for x in P[i] for y in P[j])==h}
    assert len(good)==r['candidates']
    fixed=rules({})
    menus={}
    for k,ch in options.items():
        for side in ch[0]:del fixed[tuple(side)]
        sets=[]
        for u,v in ch:
            u,v=tuple(u),tuple(v)
            sets.append(graph(P,{u:v,v:u}))
        if any(sets):
            assert all(sets)
            menus[k]=sets
    assert sorted(menus)==r['rows'] and [len(menus[k]) for k in sorted(menus)]==r['radices']
    emit(n,len(menus));emit(*L)
    send(good);send(graph(P,fixed))
    for k in sorted(menus):
        emit(len(menus[k]))
        for g in menus[k]:send(g)
with tempfile.TemporaryDirectory() as tmp:
    binary=Path(tmp)/'position'
    subprocess.run([os.getenv('CXX','g++'),'-std=c++17','-O3',str(root/'validation/position.cpp'),'-o',binary],check=True)
    rows=subprocess.check_output([binary],input=buf.getvalue().encode()).decode().splitlines()
assert len(rows)==len(scans)
total=bad=0
for s,r in zip(rows,scans):
    count,nbins,*v=map(int,s.split())
    assert count==r['assignments'] and len(v)==3*nbins
    hist=[v[j:j+3] for j in range(0,len(v),3)]
    assert hist==r['histogram']
    total+=count
    bad+=sum(w for d,e,w in hist if d>e)
    print('PASS',*r['ends'],count,hist)
assert (total,bad)==(124200,104)
print('PASS direct assignment scan',total,'corrections',bad)
