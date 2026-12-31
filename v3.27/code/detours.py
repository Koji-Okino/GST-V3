"""BFS including depth, used only to revisit the height-four failures."""
from base import *
from floors import floors
import sys

def start(n):
    return tuple(tuple(abs(i-j) for j in range(n+1)) for i in range(n+1))

def push(M,edit):
    a,b,c=edit
    legal=[(k,k if k<=a else k+c-b) for k in range(len(M[0])) if k<=a or k>=b]
    return tuple(tuple(min(r[k]+abs(z-j) for k,z in legal)
                 for j in range(len(r)+c-b)) for r in M)

def le(A,B):
    return all(x<=y for a,b in zip(A,B) for x,y in zip(a,b))

def labels(T,E,p):
    G=[[] for t in T]
    for x,y in E:G[x].append(y)
    d=len(T[p])-1
    root=start(d)
    Q=[(p,d,root,(p,))]
    L=defaultdict(list)
    L[p,d].append((root,(p,)))
    for x,k,M,w in Q:
        for y in G[x]:
            h=min(k,len(T[y])-1)
            N=push(M,E[x,y])
            if any(le(B,N) for B,_ in L[y,h]):continue
            L[y,h].append((N,w+(y,)))
            Q.append((y,h,N,w+(y,)))
    return L

def run(path):
    stats=Counter()
    rows=[]
    for a in load('data/v326_boundary.json'):
        if not a['failures']:continue
        assert a['height']==4
        T=paths(*a['endpoints'])
        R=floors(T)
        E=edits(T,book({int(i):d for i,d in a['digits'].items()}))
        for p in sorted(set(x[0] for x in a['failures'])):
            L=labels(T,E,p)
            for i,q,h in a['failures']:
                if i!=p:continue
                choices=L[q,h]
                r=len(choices[0][1])-1
                goal=tuple(tuple(R[h][x][y] for y in T[q]) for x in T[p])
                w=next(w for M,w in choices if M==goal)
                extra=len(w)-1-r
                stats[extra]+=1
                rows.append([a['endpoints'],a['digits'],p,q,h,r,extra,w])
    assert len(rows)==1520 and stats=={1:832,2:640,4:48}
    path.write_text(json.dumps(rows,separators=(',',':'))+'\n')
    print('PASS extra substitutions for 1520 examples', sorted(stats.items()))
if __name__=='__main__':run(Path(sys.argv[1]))
