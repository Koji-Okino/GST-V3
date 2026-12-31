"""Cut matrices in substitution-depth order for the worked examples."""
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

