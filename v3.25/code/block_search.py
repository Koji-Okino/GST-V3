"""Two changing positions. Construct the ordinary, unflagged graph on
local path pairs and binary shuffles and compare with block distances."""
from blocks import *
from math import comb

def check(A,B,digits):
    X,Y=paths(*A),paths(*B)
    F,G=changes(X,digits),changes(Y,digits)
    def tables(T,E):
        edit=defaultdict(list)
        for (p,q),(a,b,c) in E.items():edit[p].append((q,a,b,c))
        return edit,[local_costs(T,E,p) for p in range(len(T))]
    FX,CX=tables(X,F);GY,CY=tables(Y,G)
    nodes={}
    for i,x in enumerate(X):
        for j,y in enumerate(Y):
            nx=len(x)-1;ny=len(y)-1
            for t in combinations(range(nx+ny),ny):
                w=bytearray(nx+ny)
                for k in t:w[k]=1
                nodes[i,j,bytes(w)]=len(nodes)
    assert len(nodes)==sum(comb(len(x)+len(y)-2,len(x)-1) for x in X for y in Y)
    adj=[[] for _ in nodes]
    for (i,j,w),r in nodes.items():
        loc=[[],[]]
        for k,s in enumerate(w):
            loc[s].append(k)
            if k and w[k-1]!=s:adj[r].append(nodes[i,j,w[:k-1]+w[k-1:k+1][::-1]+w[k+1:]])
        for d,E in enumerate((FX[i],GY[j])):
            for q,a,b,c in E:
                start=loc[d][a];end=loc[d][b-1]+1
                if end-start!=b-a:continue
                word=w[:start]+bytes([d])*(c-a)+w[end:]
                adj[r].append(nodes[(q,j,word) if d==0 else (i,q,word)])
    assert all(u in adj[v] for u in range(len(adj)) for v in adj[u])
    def block(i,j,rev):
        x=bytes(len(X[i])-1);y=bytes([1])*(len(Y[j])-1)
        return nodes[i,j,y+x if rev else x+y]
    n=0
    for i in range(len(X)):
        for j in range(len(Y)):
            dist=bfs(adj,block(i,j,False))
            assert len(dist)==len(adj)
            for p in range(len(X)):
                for q in range(len(Y)):
                    for rev in (False,True):
                        val=min(tx+ty+(h*k if rev else 0) for h,tx in CX[i][p].items() for k,ty in CY[j][q].items())
                        assert dist[block(p,q,rev)]==val
                        n+=1
    print('block test',A,B,digits,'states',len(nodes),'pairs',n)
    return n
if __name__=='__main__':
    n=sum(check((584,443),(349,299),{767:z})for z in (0,1))
    n+=check((571,443),(273,36),{})
    assert n==341088
    print('PASS ordinary block distances',n)
