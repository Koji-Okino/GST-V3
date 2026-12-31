"""Build and verify simultaneous witnesses, then test the height-four boundary."""
from base import *

def graphs(T,E):
    G=[[] for t in T]
    A=defaultdict(set)
    for i,j in E:
        G[i].append(j)
    for t in T:
        for x,y in zip(t,t[1:]):
            A[x].add(y)
            A[y].add(x)
    return G,{x:bfs(A,x) for x in sorted(A)}

def target(T,p,q,D):
    return tuple(tuple(D[x][y] for y in T[q]) for x in T[p])

def common(T,E):
    # For every root, keep a shortest-path tree with the desired prefix equality.
    G,D=graphs(T,E)
    parents=[]
    for p,t in enumerate(T):
        d=bfs(G,p)
        assert len(d)==len(T)
        tree=[-1]*len(T)
        L={p:matrix(len(t)-1)}
        assert L[p]==target(T,p,p,D)
        for q in d:
            if p==q:
                continue
            required=target(T,p,q,D)
            for k in G[q]:
                if d[k]+1!=d[q]:
                    continue
                a,b,c=E[k,q]
                # Changed internal cuts are the only ones to test for this proposal.
                if all(min(D[x][T[q][a]]+l-a,D[x][T[q][c]]+c-l)==D[x][T[q][l]]
                       for x in t for l in range(a+1,c)):
                    L[q]=advance(L[k],E[k,q])
                    assert L[q]==required
                    tree[q]=k
                    break
            assert tree[q]>=0
        parents.append(tree)
    return parents

def layered(T,E,walk):
    # Zero-cost vertical edges and unit horizontal edges, evaluated one layer at a time.
    h=len(T[walk[0]])-1
    M=[list(r) for r in matrix(h)]
    for x,y in zip(walk,walk[1:]):
        a,b,c=E[x,y]
        for row in M:
            row[a+1:b]=[999]*(c-a-1)
            for j in range(1,len(row)):
                row[j]=min(row[j],row[j-1]+1)
            for j in reversed(range(len(row)-1)):
                row[j]=min(row[j],row[j+1]+1)
    return tuple(map(tuple,M))

def check_tree(T,E,trees):
    G,D=graphs(T,E)
    for p,parent in enumerate(trees):
        dist=bfs(G,p)
        for q in range(len(T)):
            w=[q]
            while w[-1]!=p:
                k=parent[w[-1]]
                assert k in G[w[-1]] and dist[k]+1==dist[w[-1]]
                w.append(k)
            assert layered(T,E,w[::-1])==target(T,p,q,D)

def marked(T,E,p):
    G,_=graphs(T,E)
    H=[len(t)-1 for t in T]
    A=defaultdict(list)
    for i in range(len(T)):
        for h in sorted(set(H)):
            if h<=H[i]:
                A[i,h]=[(j,min(h,H[j])) for j in G[i]]
    start=p,H[p]
    d=bfs(A,start)
    pred=defaultdict(list)
    for x in d:
        for y in A[x]:
            if d[y]==d[x]+1:
                pred[y].append(x)
    def gen(node):
        if node==start:
            yield (p,)
        for x in pred[node]:
            for w in gen(x):
                yield w+(node[0],)
    return d,gen

def floors(T,E):
    # Compute M_h from the undirected union of paths of length at least h.
    H=[len(t)-1 for t in T]
    R={}
    for h in set(H):
        U={v for t in T if len(t)-1==h for v in t}
        A=defaultdict(set)
        for t in T:
            if len(t)-1>=h:
                for i,j in zip(t,t[1:]):
                    A[i].add(j)
                    A[j].add(i)
        D={i:bfs(A,i) for i in sorted(A)}
        R[h]={i:{j:min(D[i][x]+D[x][j] for x in U) for j in A} for i in A}
    return R

def boundary(T,E):
    H=[len(t)-1 for t in T]
    R=floors(T,E)
    n=0
    failed=[]
    for p in range(len(T)):
        d,gen=marked(T,E,p)
        for (q,h),r in d.items():
            n+=1
            M=target(T,p,q,R[h])
            for w in gen((q,h)):
                assert len(w)==r+1 and min(H[i] for i in w)==h
                if layered(T,E,w)==M:
                    break
            else:
                failed.append([p,q,h])
    return n,failed

def run():
    trees=[]
    roll=Counter()
    small=[]
    for u,v in pairs:
        T=paths(u,v)
        H=set(len(t)-1 for t in T)
        h=max(H)
        if len(H)==1:
            if not active(u,v):
                continue
            assert kind(u,v)=='E'
            for z in settings(u,v):
                E=edits(T,book(z))
                tree=common(T,E)
                check_tree(T,E,tree)
                trees.append(dict(endpoints=[u,v],digits=z,parents=tree))
                roll[h,'settings']+=1
                roll[h,'pairs']+=len(T)**2
                roll[h,'entries']+=(len(T)*(h+1))**2
        elif h<=4 or u==584:
            for z in settings(u,v):
                E=edits(T,book(z))
                n,failed=boundary(T,E)
                small.append(dict(endpoints=[u,v],height=h,digits=z,paths=len(T),
                                  classes=n,failures=failed))
    record('trees.json',trees)
    record('boundary.json',small)
    for h in range(3,7):
        print('E',h,*(roll[h,k] for k in ('settings','pairs','entries')))
    totals=[sum(roll[h,k] for h in range(3,7)) for k in ('settings','pairs','entries')]
    assert totals==[72,82188,3673728]
    print('PASS E assignments, ordered pairs, cut entries',*totals)
    for h in (3,4,5,6,7):
        group=[a for a in small if a['height']==h]
        print('N',h,'intervals',len({tuple(a['endpoints']) for a in group}),
              'assignments',len(group),'classes',sum(a['classes'] for a in group),
              'failures',sum(len(a['failures']) for a in group),
              'per assignment',sorted(Counter(len(a['failures']) for a in group).items()))
    bad=[a for a in small if a['failures']]
    assert len(bad)==24 and sum(len(a['failures']) for a in bad)==1520
    assert {tuple(a['endpoints']) for a in bad}=={(557,514),(561,497),(571,542),(571,550)}
    assert all(a['height']==4 and a['paths']==19 and all(t[2]==3 for t in a['failures']) for a in bad)
    print('PASS boundary at height four. All six nongraded intervals below 584 pass.')
if __name__=='__main__':
    run()
