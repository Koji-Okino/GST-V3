"""No GST imports. Reconstruct covers and rule instances from cell sets.
Simulate every monotone cut map on a list containing one label at every cut.
Recount background polynomials by summing over strict inclusion intervals.
"""
import json,resource
from pathlib import Path
from collections import Counter
from functools import cache
from heapq import heappush,heappop
from itertools import product
resource.setrlimit(resource.RLIMIT_AS,(27_500_000_000,)*2)
if not __debug__:raise RuntimeError('Keep assertions enabled')
root=Path(__file__).resolve().parents[1]
def read(n):return json.loads((root/n).read_bytes())
old='parent/parent/parent/data/'
V={v['id']:frozenset(v['cells']) for v in read(old+'vertices.json')}
assert len(set(V.values()))==593
below={i:{j for j in V if V[j]<V[i]} for i in V}
down={i:sorted(row.difference(*(below[j] for j in row))) for i,row in below.items()}
@cache
def paths(i,j):
    if i==j:return ((i,),)
    return tuple((i,)+p for k in down[i] if V[k]>=V[j] for p in paths(k,j))
rules=read(old+'bridges.json')
options={v['row']:v['options'] for v in read('parent/parent/data/catalogue.json')['variables']}
active={}
for r,row in enumerate(rules):
    for a,choice in enumerate(options.get(r,[row['sides']])):
        p,q=map(tuple,choice)
        assert p[0]==q[0] and p[-1]==q[-1] and not set(p[1:-1])&set(q[1:-1])
        assert (p,q) not in active
        active[p,q]=active[q,p]=(r,a)
P2=paths(584,443);P3=paths(571,443)
assert (len(P2),len(P3))==(10,388)
def transitions(P,i,j):
    p,q=P[i],P[j]
    for a in range(len(p)-2):
        for b in range(a+2,min(len(p),a+5)):
            c=b+len(q)-len(p)
            if c<a+2 or p[:a]!=q[:a] or p[b+1:]!=q[c+1:]:continue
            tag=active.get((p[a:b+1],q[a:c+1]))
            if tag is not None:yield a,b,c,tag
def simulate(P,w,k,rows):
    # Move every marker inside a consumed block to an endpoint. Record
    # the new cut and the cost for each source cut, then play forward.
    maps=[];v=[abs(j-k) for j in range(len(P[w[-1]]))]
    for i,j in reversed(list(zip(w,w[1:]))):
        (a,b,c,(r,d)),=transitions(P,i,j)
        if r in options:assert rows[str(r)]==d
        dest=[];charges=[]
        for l in range(len(P[i])):
            if a<l<b:
                _,x,y=min((l-a+v[a],a,l-a),(b-l+v[c],c,b-l))
            else:x,y=(l if l<=a else l+c-b),0
            dest.append(x);charges.append(y)
        assert dest==sorted(dest) and all(x<=a or x>=c for x in dest)
        v=[v[x]+y for x,y in zip(dest,charges)]
        maps.append((dest,charges))
    positions=list(range(len(P[w[0]])));costs=[0]*len(positions)
    for cuts,cost in reversed(maps):
        for i,l in enumerate(positions):costs[i]+=cost[l];positions[i]=cuts[l]
        assert positions==sorted(positions)
    assert v==[c+abs(x-k) for x,c in zip(positions,costs)]
    return v
walks=steps=0
for d in read('data/plans.json'):
    P=P2 if d['ideal']=='II' else P3
    A=[];total=0
    for k,u,v in d['plans']:
        total+=len(u)+len(v)-2
        A.append([simulate(P,w,k,d['rows']) for w in (u,v)])
    s=max(sum(row[j][x] for row in A)+sum(row[1-j][y] for row in A)
          for j in [0] for x,y in product(range(len(A[0][0])),range(len(A[0][1]))))
    assert (total,s)==(d['cost'],d['slope'])
    steps+=total;walks+=4
print('PASS reconstructed walks',walks,'local rewrites',steps)
# A second marked search represents a state by the path fragments on
# either side. Matching rules are applied directly to either fragment.
def verify_witness(z,m,p,k,q,l,target):
    rows=(626,631,689,705,718,725,736,745,756)
    digits=dict(zip(rows,map(int,z)))
    selected={a:b for (a,b),(r,d) in active.items() if digits.get(r,0)==d}
    @cache
    def successors(t):
        out=[]
        for a in range(len(t)):
            for b in range(a+3,min(len(t)+1,a+6)):
                u=selected.get(t[a:b])
                if u:out.append(t[:a]+u+t[b:])
        return out
    def edges(x,y):
        if len(x)>1:yield x[:-1],x[-2:-1]+y,m
        if len(y)>1:yield x+y[1:2],y[1:],m
        for t in successors(x):yield t,y,1
        for t in successors(y):yield x,t,1
    start=(P3[p][:k+1],P3[p][k:])
    end=(P3[q][:l+1],P3[q][l:])
    D={start:0};Q=[(0,start)]
    while Q:
        cost,s=heappop(Q)
        if cost!=D[s]:continue
        if s==end:assert cost==target;return
        for a,b,c in edges(*s):
            if D.get((a,b),999)>cost+c:
                D[a,b]=cost+c;heappush(Q,(cost+c,(a,b)))
    raise AssertionError(z)
seen=set();checks=0
for line in (root/'data/census.txt').read_text().splitlines():
    values=line.split()
    if values[-2] in seen:continue
    seen.add(values[-2])
    for m in (1,2,3):
        w=list(map(int,values[5*m-3:5*m+2]))
        if w[-1]:verify_witness(values[0],m,*w);checks+=1
assert len(seen)==6
print('PASS fragment searches, first assignment of each pattern',checks)
def multiply(c,d):
    out=Counter()
    for a,b in product(c,d):out[a+b]+=c[a]*d[b]
    return out
for name,tops in read('data/sources.json').items():
    for reduced in (False,True):
        g=Counter({0:1});split=Counter({7:1})
        for i,u in enumerate(tops):
            if i==6:continue
            f=Counter()
            for x in {u}|below[u]:
                for y in {x}|below[x]:
                    if reduced and down[y]:continue
                    lengths={len(p)-1 for p in paths(x,y)}
                    if len(lengths)==1:f[next(iter(lengths))]+=1
                    else:assert i==7
            g=multiply(g,f)
            if i!=7:split=multiply(split,f)
            else:assert u==383 and not down[302] and max(map(len,paths(383,302)))==8
        d=read('parent/data/'+name+'.json')['backgrounds'][int(reduced)]
        threshold={'II':3,'III':4}[name]
        assert set(g)==set(range({'II':47,'III':42}[name]))
        totals=[]
        for f,key in [(g,'graded'),(split,'split')]:
            assert {str(k):v for k,v in f.items()}==d[key]
            totals.append(sum(y for x,y in f.items() if x>=threshold))
        print('PASS backgrounds',name,'reduced' if reduced else 'all',*totals,sum(totals))
