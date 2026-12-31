"""Read one certified list and test a set of marks. Walks use zero digits."""
from base import *
from detours import start,push,le
import argparse,struct,zlib

def select(u,v,p,q,h):
    trees=zlib.decompress((ROOT/'data/forest.zlib').read_bytes())
    assert sha(trees)=='95892ae7d85b0821bf22be91e28fa148bcb26daf32c11992b0d68326bfa43f0e'
    offset=0
    for a,b in pairs:
        T=paths(a,b)
        if len(set(map(len,T)))==1:continue
        if (a,b)==(u,v):
            if not 0<=min(p,q)<=max(p,q)<len(T):
                raise ValueError('Path index out of range')
            for _ in range(p):offset+=4*(1+struct.unpack_from('<I',trees,offset)[0])
            break
        for _ in T:offset+=4*(1+struct.unpack_from('<I',trees,offset)[0])
    else: raise ValueError('Expected a nongraded interval')
    n=struct.unpack_from('<I',trees,offset)[0]
    words=struct.unpack_from('<%dI'%n,trees,offset+4)
    E=edits(T,default)
    G=[[] for _ in T]
    for x,y in sorted(E):G[x].append(y)
    track=[]
    front=[]
    for t,word in enumerate(words):
        if t==0:x=p;k=len(T[p])-1
        else:
            parent=(word&0x7fffffff)>>8
            x,k=track[parent]
            x=G[x][word&255]
            k=min(k,len(T[x])-1)
        track.append((x,k))
        if word>>31 and x==q and h in (0,k):
            w=[q]
            while t:
                t=(words[t]&0x7fffffff)>>8
                w.append(track[t][0])
            w.reverse()
            M=start(len(T[p])-1)
            for x,y in zip(w,w[1:]):M=push(M,E[x,y])
            if any(le(R,M) for R,_ in front):continue
            front=[z for z in front if not le(M,z[0])]
            front.append((M,w))
    if not front:raise ValueError('Infeasible minimum length')
    return T,front

def solve(u,v,p,q,h,marks):
    T,F=select(u,v,p,q,h)
    X=sorted(set(marks)) or list(product(range(len(T[p])),range(len(T[q]))))
    if not all(0<=i<len(T[p]) and 0<=j<len(T[q]) for i,j in X):
        raise ValueError('Cut out of range')
    costs=[[M[i][j] for i,j in X] for M,_ in F]
    best=[min(col) for col in zip(*costs)]
    good=[r for r,row in enumerate(costs) if row==best]
    answer=dict(paths=[T[p],T[q]],h=h or 'free',marks=X,minima=best,
             compatible=bool(good),zero_digit_walks=[dict(path_indices=w,costs=row)
             for (_,w),row in zip(F,costs)])
    if good:answer['attaining_index']=good[0]
    else:
        J=list(range(len(X)))
        for t in range(len(X)):
            Y=[i for i in J if i!=t]
            if not any(all(row[i]==best[i] for i in Y) for row in costs):J=Y
        assert len(J) in (2,3)
        answer['minimal_failure']=[X[i] for i in J]
    return answer

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    for name in ['upper','lower','p','q','h']:ap.add_argument(name,type=int)
    ap.add_argument('marks',nargs='*',help='i,j pairs. Omit for full grid. Use h=0 for free.')
    args=ap.parse_args()
    try:
        X=[tuple(map(int,e.split(','))) for e in args.marks]
        if any(len(m)!=2 for m in X):raise ValueError('Expected cut pairs i,j')
        print(json.dumps(solve(args.upper,args.lower,args.p,args.q,args.h,X),indent=2))
    except ValueError as e:ap.error(str(e))
