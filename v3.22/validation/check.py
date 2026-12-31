"""Rebuild graphs by literal substitutions in paths from cell inclusion.
Uses the v3.21 audit as input. Does not import any v3.22 research code.
"""
import json, sys, subprocess, hashlib
from collections import Counter, defaultdict, deque
from itertools import product
from pathlib import Path
from math import prod
from heapq import heappop, heappush, heapify
R=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(R/'parent/validation'))
import audit as a
if not __debug__:raise RuntimeError('Enable assertions')
def load(name):return json.loads((R/name).read_bytes())

def distances(graph,s):
    seen={s:0};q=[s]
    for v in q:
        for w in graph[v]:
            if w not in seen:seen[w]=seen[v]+1;q.append(w)
    return seen

def short_checks(name,h,L,m0,B):
    x=load('data/'+name+'.json')
    w=x['proof']['rival'][0]
    paths=a.paths[w,443]
    forced=a.rule_map({},True)
    g={p:list(a.neighbours(p,forced)) for p in paths if len(p)==h+1}
    ds={p:distances(g,p) for p in g}
    assert all(len(z)==len(g) for z in ds.values())
    assert max(max(z.values()) for z in ds.values())==B
    rows=x['proof']['pairs']
    assert [(i,j,ds[p][q]) for i,p in enumerate(paths) if p in g for j,q in enumerate(paths)
            if j>i and q in g and ds[p][q]>L]==[tuple(row[:3]) for row in rows]
    costs=x['proof']['prices']
    for idx,data in costs.items():
        p=paths[int(idx)][:data['r']+1]
        assert list(p)==data['prefix']
        ps=a.paths[p[0],p[-1]]
        f={v:list(a.neighbours(v,forced)) for v in ps}
        D=distances(f,p)
        for opt,cert in zip(a.variants[data['row']],data['cert'],strict=True):
            c,i,j=cert
            assert D[ps[i]]+1==c<=data['c']
            assert len(ps[j])==len(p)-1 and ps[j] in set(a.neighbours(ps[i],{opt[0]:opt[1],opt[1]:opt[0]}))
    # Independently bound every attainable pair of threshold counts.
    tests=0
    for i,j,d,k,q,t in rows:
        u,v=costs[str(i)],costs[str(j)]
        assert t==q//k+1 and t<=m0
        for m in range(m0,42 if name=='III' else 47):
            for n,z in product(range(m+1),repeat=2):
                G=max(0,n-u['c']-1)+max(0,z-v['c']-1)
                lo=u['r']*n+v['r']*z
                hi=h*(n+z)+(m-n)*(u['r']-1)+(m-z)*(v['r']-1)
                # If all three plans cost > hm+L, S must lie in this intersection.
                assert max(lo,h*m+L+1-d,h*m+L+1-B+G)>min(hi,h*m+d-L-1)
                tests+=1
    print('PASS',name,len(rows),'forced pairs,',len(costs),'prefix certificates,',tests,'count combinations')
    roots=[col[1] for col in x['source']['columns']]+[383]
    for terminal,bg in zip((False,True),x['backgrounds'],strict=True):
        for kind in ('graded','split'):
            poly=1; base=10**48
            for root in roots:
                f=0
                if kind=='split' and root==383:f=base**7
                else:
                    for (s,t),ps in a.paths.items():
                        if a.v[s]<=a.v[root] and (not terminal or not a.edge[t]) and len(set(map(len,ps)))==1:
                            f+=base**(len(ps[0])-1)
                poly*=f
            assert 5729**len(roots)<base and sum(bg[kind].values())<base
            assert sum(base**int(k)*v for k,v in bg[kind].items())==poly
        assert sum(v for side in ('graded','split') for k,v in bg[side].items() if int(k)>=m0)==bg['total']
    print('PASS',name,'both background polynomials and reduced restrictions')

def marker():
    ps=a.paths[571,443]
    rules=a.rule_map({})
    adj=defaultdict(list)
    idx={p:i for i,p in enumerate(ps)}
    for i,p in enumerate(ps):
        for k in range(len(p)):
            for x in a.neighbours(p[:k+1],rules):
                adj[i,k].append((idx[x+p[k+1:]],len(x)-1))
            for y in a.neighbours(p[k:],rules):
                adj[i,k].append((idx[p[:k]+y],k))
    assert len(adj)==3780 and sum(map(len,adj.values()))==2*8092
    for s in adj:assert all(s in adj[t] for t in adj[s])
    assert sum(len(p)-1 for p in ps)==3392
    for floor in [7,8,9]:
        dp={(1,9):0}; values=[]
        for _ in range(10):
            q=[(v,k) for k,v in dp.items()];heapify(q)
            while q:
                d,s=heappop(q)
                if dp[s]!=d:continue
                for t in adj[s]:
                    if len(ps[t[0]])-1>=floor and dp.get(t,10**6)>d+1:
                        dp[t]=d+1; heappush(q,(d+1,t))
            values.append(dp.get((373,0)))
            nxt={}
            for (p,k),d in dp.items():
                for j in (k-1,k+1):
                    if 0<=j<len(ps[p]):
                        nxt[p,j]=min(nxt.get((p,j),10**6),d)
            dp=nxt
        assert values==[None]*floor+([19,18,18] if floor==7 else [18]*(10-floor))
        print('PASS exact crossings 0..9 at floor',floor,values)
    assert distances({p:list(a.neighbours(p,rules)) for p in ps},ps[1])[ps[373]]==18

def scan(exe):
    ps=a.paths[571,443];idx={p:i for i,p in enumerate(ps)}
    def edges(rules):
        return sorted((i,idx[q]) for i,p in enumerate(ps) for q in a.neighbours(p,rules) if i<idx[q])
    rows=[i for i,v in enumerate(a.variants) if len(v)>1 and a.v[a.book[i]['upper']]<=a.v[571]
          and a.v[443]<=a.v[a.book[i]['lower']]]
    assert rows==[626,631,689,705,718,725,736,745,756]
    base=edges(a.rule_map({},True))
    assert len(base)==880
    text=['388 9']
    def emit(x):
        text.append(str(len(x)))
        text.extend(f'{i} {j}' for i,j in x)
    emit(base)
    for i in rows:
        text.append(str(len(a.variants[i])))
        for p,q in a.variants[i]:
            emit(edges({p:q,q:p}))
    text.append(' '.join(str(len(p)-1) for p in ps))
    raw=subprocess.check_output([exe],input=('\n'.join(text)+'\n').encode())
    f=R/'data/scan.txt'
    if '--write' in sys.argv:f.write_bytes(raw)
    assert f.read_bytes()==raw
    ct=Counter()
    for k,line in enumerate(raw.splitlines()):
        j,diam,*d=map(int,line.split())
        assert j==k and len(d)==6 and diam==max(d)
        ct[diam,d[-1]]+=1
    assert ct=={(17,17):472,(18,17):2512,(18,18):13400}
    print('PASS 16384 assignments',sorted(ct.items()),hashlib.sha256(raw).hexdigest())

def replay(tag):
    stem='standard' if tag=='mixed' else 'block' if tag.startswith('floor') else tag
    p,q=[load('examples/'+stem+'_'+s+'.json') for s in ('start','target')]
    r=load('examples/'+tag+'_moves.json')
    z=r['system'];d={}
    for i in reversed(range(len(a.variants))):z,d[i]=divmod(z,len(a.variants[i]))
    assert not z
    rules=a.rule_map(d)
    word=p['steps'][:]
    swaps=0
    least=9
    for move in r['moves']:
        i,j=move[:2]
        assert 0<=i<len(word)-1
        if j==-1:
            assert len(move)==2 and not set(word[i]).intersection(word[i+1])
            word[i:i+2]=word[i:i+2][::-1]; swaps+=1
        else:
            assert 0<=j<771 and move[2] in (0,1)
            u=a.variants[j][d[j]][move[2]];v=rules[u]
            assert word[i:i+len(u)-1]==[list(z) for z in zip(u,u[1:])]
            word[i:i+len(u)-1]=[list(z) for z in zip(v,v[1:])]
        _,paths=a.project(p,word);least=min(least,len(paths[6])-1)
    assert word==q['steps'] and len(r['moves'])==r['lower']==r['upper']==swaps+r['bridges']
    assert r['swaps']==swaps
    if tag.startswith('floor'):assert least==int(tag[-1])
    print('PASS replay',tag,swaps,r['bridges'],r['upper'])

if __name__=='__main__':
    short_checks('III',9,16,33,18)
    short_checks('II',7,3,18,4)
    marker()
    for tag in ('standard','mixed','ones','floor7','floor8','floor9'):replay(tag)
    scan(sys.argv[1])
