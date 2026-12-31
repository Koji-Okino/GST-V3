"""Check all claims from selected-rule paths, paired plans and marked witnesses."""
from pathlib import Path
import sys,subprocess,io,heapq,json
root=Path(__file__).resolve().parents[1]
sys.path.insert(0,str(root/'parent/parent/code'))
from metric import (paths, pieces, graph, distances, height, switches, TOTAL, MENU,
                    Counter, defaultdict, product, combinations, prod, cache)
assert __debug__
from metric import TOP
assert json.loads((root/"data/sources.json").read_bytes())=={i:list(TOP[i]) for i in ("II","III")}
def read23(name):return (root/'data'/name).read_text()
spec={'II':(584,443),'III':(571,443)}
series=json.loads(read23('plans.json'))
assert len(series)==258
def segment(p,q):
    s=next(k for k,(a,b) in enumerate(zip(p,q)) if a!=b)-1
    tail=next(k for k,(a,b) in enumerate(zip(p[::-1],q[::-1])) if a!=b)
    return s,len(p)-tail,len(q)-tail

def table(e):
    base,alt=pieces(e)
    tags={}
    def add(edges,label):
        for i,j in edges:
            assert (i,j) not in tags
            tags[i,j]=tags[j,i]=label
    add(base,None)
    for r,groups in alt.items():
        for a,edges in enumerate(groups):add(edges,(r,a))
    return tags

def verify_plans(name):
    e=spec[name];P=paths(*e);tags=table(e);h=height(e)
    rows=switches(e);rad=[len(MENU[i]) for i in rows]
    codes=[''.join(map(str,c)) for c in product(*map(range,rad))]
    assert len(codes)==(2 if name=='II' else 16384)
    assert Counter(len(p)-1 for p in P)==({6:3,7:7} if name=='II' else {7:5,8:90,9:293})
    print(name,rows,rad,len(codes),TOTAL//len(codes))
    ALL=(1<<len(codes))-1
    flags={(r,a):sum(1<<i for i,z in enumerate(codes) if int(z[j])==a)
            for j,r in enumerate(rows) for a in range(rad[j])}
    forced=graph(e)
    L=3 if name=='II' else 16
    exceptional={}
    for i,p in enumerate(P):
        if len(p)!=h+1:continue
        for j,d in enumerate(distances(forced,i)):
            if len(P[j])==h+1 and i<j:
                assert d>=0
                if d>L:exceptional[i,j]=d
    assert Counter(exceptional.values())==({4:1} if name=='II' else {17:15,18:2})
    print('forced exceptions',exceptional)
    rival=(e[0],447 if name=='II' else 448)
    assert not switches(rival) and {len(p) for p in paths(*rival)}=={h+1}
    G=graph(rival)
    assert len(G)==(7 if name=='II' else 180)
    assert max(max(distances(G,i)) for i in range(len(G)))==L+1
    T=3 if name=='II' else 4
    masks=defaultdict(int)
    for d in series:
        if d['ideal']!=name:continue
        x,y=d['pair'];assert 0<=x<len(P) and 0<=y<len(P)
        used=set()
        def track(w,k):
            assert all(0<=i<len(P) for i in w)
            assert 0<=k<len(P[w[-1]])
            f=[abs(j-k) for j in range(len(P[w[-1]]))]
            for i,j in reversed(list(zip(w,w[1:]))):
                tag=tags[i,j]
                if tag is not None:used.add(tag)
                a,b,c=segment(P[i],P[j])
                f=f[:a+1]+[min(l-a+f[a],b-l+f[c]) for l in range(a+1,b)]+f[c:]
                assert len(f)==len(P[i])
            return f
        vectors=[];C=0
        for k,u,v in d['plans']:
            assert u[0]==x and v[0]==y and u[-1]==v[-1]
            C+=len(u)+len(v)-2
            vectors.append((track(u,k),track(v,k)))
        assert len(vectors)==2
        H=sum(max(a+b for a,b in zip(f,g)) for f,g in zip(*vectors))
        assert (C,H)==(d['cost'],d['slope'])
        if name=='II':print('row 767',d['rows'],vectors)
        assert used=={(int(r),a) for r,a in d['rows'].items()}
        bits=ALL
        for pair in used:bits &= flags[pair]
        assert bits
        if d['m']==T:
            assert H==2*h-2 and C<=(12 if name=='II' else 40)
            masks[T,x,y] |= bits
        assert C+d['m']*H<=2*(h*d['m']+L)+1
        for m in (2,3):
            if C+m*H<=2*(h*m+L)+1:masks[m,x,y] |= bits
            if C+m*H<=2*(h*m+L+1)+1:masks[-m,x,y] |= bits
    for (x,y),d in exceptional.items():
        assert masks[T,x,y]==ALL
        if d==18:assert masks[-2,x,y]==masks[-3,x,y]==ALL
    return codes,exceptional,masks

def small():
    codes,exc,_=verify_plans('II')
    e=spec['II'];P=paths(*e)
    for z in codes:
        G=graph(e,{767:int(z)})
        assert max(max(distances(G,i)) for i in range(len(P)))==4+int(z)
        for m in (1,2):
            D={(0,0):0};q=[(0,0,0)]
            while q:
                d,i,k=heapq.heappop(q)
                if D[i,k]!=d:continue
                out=[(i,l,m) for l in (k-1,k+1) if 0<=l<len(P[i])]
                for j in G[i]:
                    a,b,c=segment(P[i],P[j])
                    if k<=a or k>=b:out.append((j,k if k<=a else k+c-b,1))
                for j,l,w in out:
                    if d+w<D.get((j,l),999):
                        D[j,l]=d+w;heapq.heappush(q,(d+w,j,l))
            assert D[9,7]==7*m+4
    print('PASS II marked lower bounds 11,18 under both choices')

def large(exe):
    codes,exc,masks=verify_plans('III');e=spec['III'];P=paths(*e)
    assert len(P)==388 and sum(map(len,P))==3780
    idx=io.StringIO()
    def put(*args):print(*args,file=idx)
    put(*(len(p)-1 for p in P))
    def send(edges):
        put(len(edges))
        for i,j in edges:put(i,j,*segment(P[i],P[j]))
    base,alt=pieces(e);assert len(base)==880
    send(base)
    for r in switches(e):
        put(len(alt[r]))
        for part in alt[r]:send(part)
    put(len(exc))
    for p,q in exc:put(p,q)
    scan=(root/'parent/data/scan.txt').read_text().splitlines()
    lines=read23('census.txt').splitlines()
    assert len(scan)==len(lines)==len(codes)
    counts=Counter();thresholds={};late=Counter();pairs=Counter()
    def sign(a,b):return '<' if a<b else '=' if a==b else '>'
    for i,z in enumerate(codes):
        line=lines[i].split()
        assert len(line)==19 and line[0]==z
        d=int(line[1]);assert [i,d]==list(map(int,scan[i].split()[:2])) and d in (17,18)
        vals=list(map(int,line[2:17]));u,v,w=vals[4::5]
        assert u in (25,26,27) and v in (0,35) and w in (0,44)
        word=sign(d,17)+sign(u,26)+sign(v,35)+sign(w,44)+'<'
        assert line[17]==word and int(line[18])==word.index('<')
        counts[word]+=1;thresholds[z]=word.index('<')
        if w:late[z[5]+z[7]]+=1
        put(z,d,*vals);listed=[]
        for m,value in ((2,v),(3,w)):
            if value:continue
            assert all(masks[m,x,y]>>i&1 for x,y in exc),(m,z)
            if m==2:
                listed=sorted((x,y) for (t,x,y),bits in masks.items()
                              if t==2 and len(P[x])==9 and len(P[y])==10 and bits>>i&1)
                pairs.update(listed)
        put(len(listed))
        for x,y in listed:put(x,y)
    assert counts=={'>>==<':5216,'>==<<':8972,'>=<<<':1724,'===<<':148,'==<<<':313,'=<<<<':11}
    print('words',counts,'thresholds',Counter(thresholds.values()))
    assert late=={'10':3520,'01':1696}
    print('late',late,'mixed coverage',pairs)
    for t,n in sorted(Counter(thresholds.values()).items()):print('threshold',t,n,n*(TOTAL//len(codes)))
    for j,r in enumerate(switches(e)):
        group={}
        for z,t in thresholds.items():
            k=z[:j]+z[j+1:]
            if k in group and t!=thresholds[group[k]]:
                print('essential',r,group[k],thresholds[group[k]],z,t)
                break
            group[k]=z
        else:raise AssertionError(r)
    print('PASS all 258 pairs of plans and sign obligations',flush=True)
    subprocess.run([exe],input=idx.getvalue().encode(),check=True)
if __name__=='__main__':
    small()
    large(sys.argv[1])
