"""Construct union graphs, rule simulation costs and the path-pair criterion."""
from base import *
from floors import floors
import sys
from zipfile import ZipFile

ends=(497,489,479,443)
def provenance(archive,pdf):
    expected=load('data/origin.json')
    assert sha(Path(archive).read_bytes())==expected['zip']
    with ZipFile(archive) as f:
        names=f.namelist()
        manifest=f.read('SHA256SUMS.txt').decode().splitlines()
        assert len(set(names))==len(names)==49 and len(manifest)==48
        assert {s.split('  ',1)[1] for s in manifest}==set(names)-{'SHA256SUMS.txt'}
        for s in manifest:
            h,n=s.split('  ',1)
            assert sha(f.read(n))==h
        for name in expected['inputs']:
            assert f.read(name)==(ROOT/name).read_bytes()
        b=Path(pdf).read_bytes()
        assert sha(b)==expected['pdf'] and b==f.read('GST_v3.27_EN.pdf')
    print('PASS v3.27 ZIP, 48 hashes, standalone PDF and five inputs')

def criterion(v):
    T=paths(571,v)
    X=[i for i,t in enumerate(T) if t[:4]==(571,557,521,519) and set(t)&{499,491,481,445}]
    Y=[i for i,t in enumerate(T) if t[:5]==(571,570,567,564,550)]
    assert max(X)<min(Y) and len(Y)==2
    assert all(len(T[i])==max(map(len,T)) for i in X+Y)
    return X,Y

@cache
def penalties(r):
    u,v=rows[r]['upper'],rows[r]['lower']
    T=paths(u,v)
    ks=[k for k in active(u,v) if k!=r]
    opt=[[T.index(tuple(s)) for s in pair] for pair in var[r]]
    costs=[0]*len(opt)
    count=tests=longest=0
    for ds in product(*(range(len(var[k])) for k in ks)):
        rules=book(dict(zip(ks,ds)))
        for side in var[r][0]:del rules[tuple(side)]
        G=[[] for t in T]
        for (x,y),(a,b,c) in edits(T,rules).items():
            assert a>0 or b<len(T[x])-1
            if b==c:G[x].append(y)
        D={i:bfs(G,i) for z in opt for i in z}
        count+=1
        for d,(x,y) in enumerate(opt):
            for i,j in opt:
                assert i in D[x] and j in D[y]
                costs[d]=max(costs[d],D[x][i]+D[y][j])
                tests+=2
                longest=max(longest,D[x][i],D[y][j])
    return [count,tests,longest,costs]

@cache
def graph(u,v):
    # Each edge is a single contiguous replacement. Index both sides together
    # since the same side can occur under more than one option.
    T=paths(u,v)
    ix={t:i for i,t in enumerate(T)}
    rules=defaultdict(list)
    for r,row in enumerate(rows):
        if not (V[v]<=V[row['lower']] and V[row['upper']]<=V[u]):continue
        for d,op in enumerate(var.get(r,[row['sides']])):
            a,b=map(tuple,op)
            assert 3<=len(a)<=5 and 3<=len(b)<=5 and a!=b
            assert a in paths(row['upper'],row['lower']) and b in paths(row['upper'],row['lower'])
            tag=(r,d,penalties(r)[3][d]) if r in var else (-1,-1,0)
            rules[a].append((b,tag))
            rules[b].append((a,tag))
    E={}
    for x,t in enumerate(T):
        for l in range(len(t)-2):
            for b in range(l+2,min(l+5,len(t))):
                for w,tag in rules.get(t[l:b+1],[]):
                    y=ix[t[:l]+w+t[b+1:]]
                    assert (x,y) not in E
                    E[x,y]=(l,b,l+len(w)-1,*tag)
    for (x,y),(a,b,c,*tag) in E.items():
        assert E[y,x]==(a,c,b,*tag)
    assert {key:e[:3] for key,e in E.items() if e[4]<=0}==edits(T,default)
    return E

def allowed(e,choices):
    return e[3] not in choices or choices[e[3]]==e[4]

def capacity():
    out={}
    for ideal,t in src.items():
        for pos in (6,7):
            if not any(kind(*e)=='N' for e in below(t[pos])):continue
            # E is allowed only with matching paths. Its height is counted.
            cap={i:n for i,x in enumerate(t) if i!=pos
                 if (n:=max(len(paths(*e)[0])-1 for e in below(x) if kind(*e)!='N'))}
            out[ideal+str(pos)]=cap
            for v in ends+(530,):
                if (571,v) in below(t[pos]):assert ideal=='III' and pos==6
    assert sum(out['III6'].values())==41
    assert all((571,v) in below(src['III'][6]) for v in ends+(530,))
    return out

def produce(model,info):
    assert all(sha((ROOT/n).read_bytes())==h for n,h in load('data/origin.json')['inputs'].items())
    costs={r:penalties(r) for r in sorted(var)}
    assert len(costs)==23 and sum(a[0] for a in costs.values())==29
    assert sum(a[1] for a in costs.values())==2224
    assert max(a[2] for a in costs.values())==5
    assert len({(r['upper'],r['lower']) for r in rows})==771
    assert Counter(kind(*e) for e in pairs)=={'D':5625,'E':15,'N':89}
    intervals=[e for e in pairs if kind(*e)=='N']
    match={v:criterion(v) for v in ends}
    assert [len(match[v][0]) for v in ends]==[2,5,9,14]
    stats=[]
    with open(model,'w') as f:
        def put(*a):print(*a,file=f)
        put(len(intervals))
        for u,v in intervals:
            T=paths(u,v)
            E=graph(u,v)
            R=floors(T)
            vertices=sorted(set().union(*map(set,T)))
            weight=prod(len(var[i]) for i in active(u,v))
            put(u,v,len(T),len(E),len(R),len(vertices),weight)
            for t in T:put(len(t)-1,*(vertices.index(x) for x in t))
            for (x,y),e in sorted(E.items()):put(x,y,*e[:3])
            for h in sorted(R):
                put(h)
                for x in vertices:put(*(R[h].get(x,{}).get(y,-1) for y in vertices))
            for key,e in sorted(E.items()):put(*e[3:])
            X,Y=match[v] if u==571 and v in match else ([],[])
            put(*(1 if j in X else 2 if j in Y else 0 for j in range(len(T))))
            stats.append([u,v,len(T),len(E),weight])
    a=capacity()
    print('PASS 5,729 intervals, 89 union graphs, 23 rows, 29 settings, 2,224 connector checks')
    print('PASS background capacities',sorted((k,sum(b.values())) for k,b in a.items()))
    Path(info).write_text(json.dumps(dict(costs=costs,background=a,intervals=stats,criterion=match),indent=1,sort_keys=True)+'\n')

if __name__=='__main__':
    if sys.argv[1]=='origin':provenance(*sys.argv[2:])
    else:produce(*sys.argv[1:])
