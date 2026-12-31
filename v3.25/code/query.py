"""Evaluate a pair of shuffles with the same local background paths.
Arguments are z, p, q and two words, e.g. 1 0 0 abcdefghi....... ......abcdefghi.
Each dot represents a focal step. Other letters name graded positions.
"""
from model import *
from collections import Counter
@cache
def tables():return {(r['z'],r['p'],r['q'],r['visit']): r for r in load('walks.json')}
def decode(w):
    count=Counter();cuts={};t=0
    for a in w:
        if a=='.':t+=1
        elif a.isascii() and a.isalpha():
            count[a]+=1;cuts[a,count[a]]=t
        else:raise ValueError('Use only dots and ASCII letters')
    return t,cuts
def solve(z,p,q,a,b):
    if z not in (0,1) or p not in range(10) or q not in range(10):raise ValueError('Check row digit and path indices')
    t,X=decode(a);u,Y=decode(b)
    if t!=len(P[p])-1 or u!=len(P[q])-1 or X.keys()!=Y.keys():raise ValueError('Check lengths and background multiplicities')
    rank={v:k for k,v in enumerate(Y)}
    K=sum(rank[x]>rank[y] for x,y in combinations(X,2))
    r={'m':len(X),'background_inversions':K}
    for name,flag in [('long_only',0),('short_visit',1)]:
        d=tables().get((z,p,q,flag))
        r[name]=None if d is None else len(d['walk'])-1+K+sum(d['cost'][X[e]][Y[e]] for e in X)
    r['distance']=min(v for v in [r['long_only'],r['short_visit']] if v is not None)
    if p==q:
        r['swaps_only']=K+sum(abs(X[e]-Y[e]) for e in X)
        r['saving']=r['swaps_only']-r['distance']
    if p==q==0:
        N=sum(min(X[e],Y[e])==0 and max(X[e],Y[e])>=4 for e in X)
        B=2*sum(max(0,min(X[e],Y[e],4-X[e],4-Y[e])) for e in X)
        r.update(N=N,B=B)
        assert r['saving']==max(0,N-B-(6+2*z))
    return r
if __name__=='__main__':
    import argparse
    parser=argparse.ArgumentParser(description=__doc__)
    for s in ('z','p','q'):parser.add_argument(s,type=int)
    parser.add_argument('first');parser.add_argument('second')
    args=parser.parse_args()
    try:print(json.dumps(solve(args.z,args.p,args.q,args.first,args.second),indent=2))
    except ValueError as ex:parser.error(str(ex))
