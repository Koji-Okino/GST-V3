"""Verify universal walks by unweighted shortest paths on a flagged graph
and a layered graph for each certificate. No call to the certificate builder.
"""
from model import *
from query import solve
from collections import deque
def weighted(G,start):
    # Edges have weight zero for layer changes and one for cut moves.
    dist={start:0};que=deque([start])
    while que:
        u=que.popleft()
        for v,h in G[u]:
            if dist.get(v,10**6)>dist[u]+h:
                dist[v]=dist[u]+h
                if h:que.append(v)
                else:que.appendleft(v)
    return dist
def check():
    seen=set();cells=0
    for z in (0,1):
        E=changes(P,z);T=defaultdict(list)
        for i,j in E:
            for f in (0,1):
                if f or i in L:T[i,f].append((j,int(f or j in S)))
        for p in range(10):
            reach=bfs(T,(p,int(p in S)))
            for row in load('walks.json'):
                if row['z']!=z or row['p']!=p:continue
                q,f,w=row['q'],row['visit'],row['walk']
                assert (z,p,q,f) not in seen;seen.add((z,p,q,f))
                assert w[0]==p and w[-1]==q and len(w)-1==reach[q,f] and int(any(k in S for k in w))==f
                G=defaultdict(list)
                for k,x in enumerate(w):
                    for i in range(len(P[x])-1):
                        G[k,i].append(((k,i+1),1));G[k,i+1].append(((k,i),1))
                    if k+1<len(w):
                        a,b,c=E[x,w[k+1]]
                        for i in range(len(P[x])):
                            if a<i<b:continue
                            j=i if i<=a else i+c-b
                            assert P[x][i]==P[w[k+1]][j]
                            G[k,i].append(((k+1,j),0))
                for i in range(len(P[p])):
                    d=weighted(G,(0,i))
                    assert [d[len(w)-1,j] for j in range(len(P[q]))]==row['cost'][i]==lower(p,q,f)[i]
                    cells+=len(P[q])
            assert set(reach)=={(q,f) for t,u,q,f in seen if (t,u)==(z,p)}
    assert (len(seen),cells)==(298,18130)
    print('PASS layered graphs',len(seen),'walks',cells,'entries')
    totals,top=graded_heights()
    assert totals==set(range(47)) and max(top.values())==9
    token=''.join(chr(65+k)*length for k,length in enumerate(top.values()))
    for z in [0,1]:
        for m in sorted(totals):
            A=token[:m];R='.......'
            r=solve(z,0,0,A+R,R+A)
            assert (r['long_only'],r['short_visit'])==(7*m,6*m+6+2*z)
            for a in range(m+1):
                r=solve(z,0,0,A[:a]+'.'+A[a:]+'......',R+A)
                assert r['distance']==6*m+min(a,6+2*z)
    print('PASS 94 block comparisons and 2256 split placements over graded heights 0..46')
    G='abcdefghi'
    assert all(nxt[i] for i in [src[k] for k in (2,3,9,12,14,15,16,17,18)])
    for a,b in [(G+'.......','......'+G+'.'),('.'+G+'......','.......'+G)]:
        print('height nine',a,b,solve(1,0,0,a,b))
    chosen=[2,3,9,12,14,15,16,17,18,7]
    ends=[432,36,469,28,286,144,44,407,283,320]
    assert all(w in nxt[src[i]] for i,w in zip(chosen,ends))
    print('PASS nine unit intervals and the stationary token in II')
    # A stationary token at cut 2 costs four extra exchanges on a short visit.
    for k in (0,2):
        x=solve(1,0,0,G+'.'*k+'j'+'.'*(7-k),'.'*k+'j'+'.'*(7-k)+G)
        print('stationary cut',k,x)
        assert x['swaps_only']==72 and x['distance']==(71 if k==0 else 72)
if __name__=='__main__':check()
