"""GST v3.40. Run with Python 3.11+ on Linux/WSL, assertions enabled."""
import resource
LIMIT=27500000000
soft,hard=resource.getrlimit(resource.RLIMIT_AS)
resource.setrlimit(resource.RLIMIT_AS,(min(v for v in (soft,hard,LIMIT) if v>=0),hard))
from pathlib import Path
from itertools import product,combinations
from collections import Counter,deque
from math import comb,factorial,prod
import json,sys
assert __debug__
root=Path(__file__).resolve().parents[1]
def emit(name,s):
    p=root/'results'/name
    if sys.argv[1:]==['--write']:p.write_bytes(s.encode())
    else:assert p.read_bytes()==s.encode(),name
# Parse the inherited precedence lists. Check the two components and internal extension counts.
lines=iter((root/'data/posets.txt').read_text().splitlines())
def extensions(s,edges):
    if not s:return 1
    return sum(extensions(s-{x},edges) for x in s if not any(a in s and b==x for a,b in edges))
for _ in range(int(next(lines))):
    r,u,v,n,m,flag=map(int,next(lines).split())
    ed=[tuple(map(int,next(lines).split())) for i in range(m)]
    if r not in (7,15,17):continue
    a,b,h={7:(3,4,3),15:(5,4,12),17:(2,5,6)}[r]
    A=set(range(a));B=set(range(a,n))
    assert len(B)==b and all((x in A)==(y in A) for x,y in ed)
    for s in (A,B):
        t={min(s)}
        for i in s:t|={x for e in ed if t.intersection(e) for x in e}
        assert t==s
    assert extensions(A,ed)*extensions(B,ed)==h
# Build all sign vertices and one-coordinate changes via zero.
pat=['+*+','*++','-+*','-*-','*--','+-*']
V=[''.join(s) for s in product('+-0',repeat=3) if any(all(x=='*' or x==y for x,y in zip(p,s)) for p in pat)]
def adjacent(s,t):
    d=[(x,y) for x,y in zip(s,t) if x!=y]
    return len(d)==1 and '0' in d[0]
edges=[(s,t) for s,t in combinations(V,2) if adjacent(s,t)]
assert len(V)==12 and len(edges)==12 and all(sum(s in e for e in edges)==2 for s in V)
def routes(p):
    if p[-1]=='-0-':yield p;return
    for s in V:
        if s not in p and adjacent(s,p[-1]):yield from routes(p+[s])
paths=list(routes(['+0+']))
assert len(paths)==2 and all(len(p)==7 for p in paths)
emit('signs.json',json.dumps(dict(edges=edges,routes=paths),indent=2)+'\n')
def hook(rows):
    return factorial(sum(rows))//prod(k-j+sum(t>j for t in rows[i+1:]) for i,k in enumerate(rows) for j in range(k))
def bfs(g,start):
    q=deque([start]);d={start:0};c=Counter({start:1})
    while q:
        x=q.popleft()
        for y in g[x]:
            if y not in d:d[y]=d[x]+1;q.append(y)
            if d[y]==d[x]+1:c[y]+=c[x]
    return d,c
def grid(a,b):
    n=a*b
    W=[''.join(w) for w in product('AB',repeat=a+b) if w.count('A')==a]
    def nb(w):
        return [w[:i]+w[i:i+2][::-1]+w[i+2:] for i in range(len(w)-1) if w[i]!=w[i+1]]
    g={w:nb(w) for w in W};lo,hi=W[0],W[-1]
    d,f=bfs(g,lo);e,h=bfs(g,hi)
    acts={}
    for w in W:
        row=[i-j for j,i in enumerate(k for k,x in enumerate(w) if x=='A')]
        assert sum(row)==d[w]==n-e[w]
        assert f[w]==hook(row[::-1]) and h[w]==hook([b-x for x in row])
        acts[w]=comb(n,d[w])*f[w]*h[w]
    emit(f'words_{a}x{b}.csv','word,k,left,right,A\n'+''.join(f'{w},{d[w]},{f[w]},{h[w]},{acts[w]}\n' for w in W))
    assert sum(acts.values())==2**n*f[hi]
    return W,g,d,e,f[hi],acts
def reverse(a,b):
    W,g,d,e,F,A=grid(a,b);n=a*b
    # Direct DP over ordered side words. Count all routes, pointwise minima,
    # and paths with a full cross disagreement at an interior time.
    rank=lambda w:[i-j for j,i in enumerate(k for k,x in enumerate(w) if x=='A')]
    ranks={w:rank(w) for w in W}
    layer={(W[0],W[-1]):(1,1,0)}
    for t in range(1,2*n+1):
        new=Counter();low=Counter();bad=Counter()
        for (x,y),(c,l,z) in layer.items():
            for p,q in [(i,y) for i in g[x] if d[i]>d[x]]+[(x,j) for j in g[y] if e[j]>e[y]]:
                cost=sum(abs(i-j) for i,j in zip(ranks[p],ranks[q]))
                assert abs(t-n)<=cost<=n
                new[p,q]+=c
                if cost==abs(t-n):low[p,q]+=l
                bad[p,q]+=c if cost==n and t<2*n else z
        layer={k:(v,low[k],bad[k]) for k,v in new.items()}
    R,M,Z=layer[W[-1],W[0]]
    assert R==comb(2*n,n)*F**2 and M==sum(i*i for i in A.values()) and Z==0
    return dict(F=F,R=R,M=M,extra_peak_paths=Z)
out={7:reverse(3,4),17:reverse(2,5)}
W,g,d,e,F,A=grid(5,4)
# Product graph BFS directly from the signed pair.
G={(x,y):[(i,y) for i in g[x]]+[(x,j) for j in g[y]] for x in W for y in W}
D,C=bfs(G,(W[0],W[-1]))
assert all(D[w,w]==20 and C[w,w]==A[w] for w in W)
R=2*out[7]['R']*out[17]['R'];M=2*out[7]['M']*out[17]['M']
freq=Counter(A[x]*A[y] for x in W for y in W)
mult=2*2*3*2*12*6
assert sum(freq.values())*mult==2*108864*126
emit('counts.csv','all_shortest,pointwise_by_route,ordered_endpoints\n'+''.join(f'{R*i},{M*i},{mult*freq[i]}\n' for i in sorted(freq)))
out[15]=dict(F=F,distinct_A=len(set(A.values())),minimum=min(A.values()),maximum=max(A.values()),sum_A=sum(A.values()))
out['pairs']=dict(number=mult*len(W)**2,distinct_counts=len(freq),least=R*min(freq),most=R*max(freq),total=mult*R*sum(A.values())**2,route_minimal_total=mult*M*sum(A.values())**2)
for n in (12,10):
    costs=list(range(22,43))
    for k in (n,22-n):costs.extend(42-k+abs(i-k) for i in range(1,2*k+1))
    costs.extend(range(41,21,-1))
    assert len(costs)==85 and [i for i,c in enumerate(costs) if c==42]==[20,20+2*n,64]
    out[str(n)+'_first']=dict(sum_cost=sum(costs),peaks=[20,20+2*n,64])
    emit(f'lower_{n}.csv','move,cost\n'+''.join(f'{i},{c}\n' for i,c in enumerate(costs)))
from fractions import Fraction
def area(a,b):
    W,g,d,e,F,A=grid(a,b)
    ranks={w:[i-j for j,i in enumerate(k for k,x in enumerate(w) if x=='A')] for w in W}
    layer={(W[0],W[-1]):Counter({0:1})}
    for t in range(1,2*a*b+1):
        nxt={}
        for (x,y),poly in layer.items():
            for p,q in [(i,y) for i in g[x] if d[i]>d[x]]+[(x,j) for j in g[y] if e[j]>e[y]]:
                cost=sum(abs(i-j) for i,j in zip(ranks[p],ranks[q]))
                k=(cost-abs(t-a*b))//2
                assert abs(t-a*b)+2*k==cost
                dest=nxt.setdefault((p,q),Counter())
                for u,c in poly.items():dest[u+k]+=c
        layer=nxt
    return layer[W[-1],W[0]]
P=area(3,4);Q=area(2,5);T=Counter()
for i,c in P.items():
    for j,k in Q.items():T[i+j]+=c*k
assert 2*sum(T.values())==R and 2*T[0]==M
assert set(T)==set(range(max(T)+1))
emit('area.csv','index,P7,P17,product,total_cost\n'+''.join(f'{i},{P[i]},{Q[i]},{T[i]},{2906+2*i}\n' for i in sorted(T)))
out['area']=dict(degrees=[max(P),max(Q),max(T)],min_fraction=str(Fraction(M,R)),max_cost=2906+2*max(T),leading=T[max(T)],mean=str(2906+Fraction(2*sum(i*c for i,c in T.items()),sum(T.values()))))

s=json.dumps(out,indent=2)+'\n';emit('summary.json',s);print(s)
