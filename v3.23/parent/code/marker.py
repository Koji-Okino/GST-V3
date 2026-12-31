"""One outside block at a marked cut. Local moves cost one, marker crossings cost m."""
from shared import *
from heapq import heappop,heappush
E=(571,443)

@cache
def edges(e,system):
    ps=paths(*e)
    g=graph(e,decode(system))
    adj=defaultdict(list)
    for i,p in enumerate(ps):
        for k in range(len(p)):
            for t in (k-1,k+1):
                if 0<=t<len(p):
                    adj[i,k].append(((i,t),None))
        for j in g[i]:
            q=ps[j]
            move,=local_route(e,p,q,decode(system))
            start,row,side=move
            a,b=MENU[row][decode(system).get(row,0)]
            l,r=(a,b) if side==0 else (b,a)
            for k in range(len(p)):
                if k<=start:
                    adj[i,k].append(((j,k),move))
                elif k>=start+len(l)-1:
                    adj[i,k].append(((j,k+len(r)-len(l)),move))
    return adj

def shortest(e,system,first,last,m,floor):
    ps=paths(*e)
    adj=edges(e,system)
    if type(m)!=int or m<1 or first not in adj or last not in adj or not (0<=floor<min(len(ps[first[0]]),len(ps[last[0]]))):
        raise ValueError('Invalid marked state, block length or floor')
    queue=[(0,first)]; dist={first:0}; back={}
    while queue:
        d,s=heappop(queue)
        if dist[s]!=d:continue
        if s==last:break
        for t,r in adj[s]:
            if len(ps[t[0]])-1<floor:continue
            v=d+(m if r is None else 1)
            if t not in dist or v<dist[t]:
                back[t]=(s,r)
                dist[t]=v
                heappush(queue,(v,t))
    if last not in dist:raise ValueError("Unreachable")
    trace=[]
    t=last
    while t!=first:
        s,r=back[t]
        trace.append((s,t,r))
        t=s
    return dist[last],trace[::-1]

def expand(trace,m):
    moves=[]
    for (i,k),(j,t),r in trace:
        if r is None:
            assert i==j and abs(k-t)==1
            if t>k:moves.extend([n,-1] for n in range(k+m-1,k-1,-1))
            else:moves.extend([n,-1] for n in range(k-1,k+m-1))
        else:
            pos,row,side=r
            moves.append([pos+(m if pos>=k else 0),row,side])
    return moves

if __name__=='__main__':
    from argparse import ArgumentParser
    parser=ArgumentParser(description=__doc__)
    parser.add_argument('--m',type=int,default=41)
    parser.add_argument('--floor',type=int,choices=(7,8,9),default=7)
    parser.add_argument('--system',type=int,default=0)
    a=parser.parse_args()
    try:
        cost,path=shortest(E,a.system,(1,9),(373,0),a.m,a.floor)
    except ValueError as exc:parser.error(str(exc))
    print(json.dumps(dict(weighted_cost=cost,crossings=sum(r is None for x,y,r in path),
                          trace=path),indent=2))
