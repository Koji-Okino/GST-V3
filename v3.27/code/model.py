"""Recover the path graphs, check local replacements, and write finite inputs."""
from base import *
from floors import floors
from zipfile import ZipFile
import sys

def provenance(a,b):
    srcmeta=load('data/origin.json')
    assert sha(Path(a).read_bytes()) == srcmeta['archive_sha256']
    with ZipFile(a) as z:
        names=z.namelist()
        lines=z.read('SHA256SUMS.txt').decode().splitlines()
        assert len(set(names))==len(names)==46 and len(lines)==45
        assert {s.split('  ',1)[1] for s in lines}==set(names)-{'SHA256SUMS.txt'}
        for s in lines:
            h,n=s.split('  ',1)
            assert sha(z.read(n))==h
        for n,h in srcmeta['members'].items():
            assert z.read('data/'+n)==(ROOT/'data'/n).read_bytes()
        assert z.read('results/boundary.json')==(ROOT/'data/v326_boundary.json').read_bytes()
        pdf=z.read('GST_v3.26_EN.pdf')
        assert pdf==Path(b).read_bytes() and sha(pdf)==srcmeta['standalone_sha256']
    print('PASS v3.26 archive, 45 hashes, English PDF, five inputs and boundary table')

def validate():
    meta=load('data/origin.json')['members']
    assert len(meta)==5
    assert all(sha((ROOT/'data'/n).read_bytes())==h for n,h in meta.items())
    assert len({(r['upper'],r['lower']) for r in rows})==771
    for r,row in enumerate(rows):
        for opt in var.get(r,[row['sides']]):
            assert len(opt)==2 and opt[0]!=opt[1]
            for t in opt:
                assert 2<=len(t)-1<=4 and tuple(t) in paths(row['upper'],row['lower'])
    # At each variable row, join every ordered pair of options, separately
    # on each side, with strictly internal rules and at constant length.
    stats=[]
    for r in sorted(var):
        u,v=rows[r]['upper'],rows[r]['lower']
        T=paths(u,v)
        sides=[[T.index(tuple(op[i])) for op in var[r]] for i in [0,1]]
        internal=sorted(set(active(u,v))-{r})
        settings_count=tests=longest=0
        for digs in product(*(range(len(var[k])) for k in internal)):
            ch=dict(zip(internal,digs))
            rules=book(ch)
            for t in var[r][0]:
                del rules[tuple(t)]
            E=edits(T,rules)
            G=[[] for t in T]
            for (p,q),(a,b,c) in E.items():
                assert a>0 or b<len(T[p])-1
                if b==c:
                    G[p].append(q)
            settings_count+=1
            for S in sides:
                for p in S:
                    d=bfs(G,p)
                    for q in S:
                        assert q in d and len(T[p])==len(T[q])
                        tests+=1
                        longest=max(longest,d[q])
        stats.append([r,u,v,len(var[r]),internal,settings_count,tests,longest])
    assert len(stats)==23
    return stats

def produce(path):
    stats=validate()
    counts=Counter(kind(u,v) for u,v in pairs)
    assert counts=={'D':5625,'N':89,'E':15}
    intervals=[(u,v) for u,v in pairs if kind(u,v)=='N']
    hist=Counter()
    with open(path,'w') as fp:
        def put(*a): print(*a,file=fp)
        put(len(intervals))
        for u,v in intervals:
            T=paths(u,v)
            E=edits(T,default)
            R=floors(T)
            vertices=sorted({x for t in T for x in t})
            hist[max(R)]+=1
            put(u,v,len(T),len(E),len(R),len(vertices),prod(len(var[i]) for i in active(u,v)))
            for t in T: put(len(t)-1,*(vertices.index(x) for x in t))
            for (x,y),e in sorted(E.items()): put(x,y,*e)
            for h in sorted(R):
                put(h)
                for x in vertices:put(*(R[h].get(x,{}).get(y,-1) for y in vertices))
    print('PASS 5729 intervals, 89 nongraded by height',sorted(hist.items()))
    print('PASS 23 variable rows, internal settings',sum(r[5] for r in stats),
          'ordered side tests',sum(r[6] for r in stats),'max connector',max(r[7] for r in stats))
    return stats

if __name__=='__main__':
    if sys.argv[1]=='origin':
        provenance(*sys.argv[2:])
    else:
        stats=produce(sys.argv[1])
        Path(sys.argv[2]).write_text(json.dumps(stats,indent=2)+'\n')
