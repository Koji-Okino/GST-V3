"""Turn failed simultaneous witnesses into actual distance gaps."""
from walks import *
def test(T,E,p,q,h,d,gen,R):
    goal=target(T,p,q,R[h])
    X=[layered(T,E,w) for w in gen((q,h))]
    # One bit per shortest walk. A set bit means failure at this cut pair.
    bad={(i,j):sum(1<<k for k,Y in enumerate(X) if Y[i][j]>x)
         for i,row in enumerate(goal) for j,x in enumerate(row)}
    all_bad=(1<<len(X))-1
    F=[(k,) for k,v in bad.items() if v==all_bad]
    if not F:
        F=[(u,v) for u,v in combinations(bad,2) if bad[u]|bad[v]==all_bad]
    assert F and h==3
    def gap(U):
        if (q,4) not in d:
            return 1
        return d[q,4]-d[q,3]+sum(R[4][T[p][i]][T[q][j]]-goal[i][j] for i,j in U)
    seq=max(F,key=gap)
    marks=sorted(seq+((0,4),)*max(0,1-gap(seq)))
    assert gap(marks)>0
    if (q,4) in d:
        assert R[4][T[p][0]][T[q][4]] == 4 and goal[0][4] == 3
        assert set(k for s,k in d if s==q) == {3,4}
    else:
        assert set(k for s,k in d if s==q) == {3}
    cost=d[q,h]+sum(goal[i][j] for i,j in marks)
    exact=min(d[q,h]+sum(M[i][j] for i,j in marks) for M in X)
    assert min(exact,cost+gap(marks) if (q,4) in d else exact)==cost+1
    return len(seq),marks,cost
def scan():
    count=Counter()
    rows=[]
    for a in load('results/boundary.json'):
        if not a['failures']:
            continue
        T=paths(*a['endpoints'])
        E=edits(T,book({int(r):x for r,x in a['digits'].items()}))
        R=floors(T,E)
        for p,q,h in a['failures']:
            d,gen=marked(T,E,p)
            k,L,c=test(T,E,p,q,h,d,gen,R)
            count[k,len(L)]+=1
            rows.append([a['endpoints'],a['digits'],p,q,k,L,c,c+1])
    counts = Counter((tuple(e), k) for e,d,p,q,k,L,c,w in rows)
    assert counts == {(e,k):n for e in [(557,514),(561,497),(571,542),(571,550)]
                      for k,n in [(1,360),(2,20)]}
    assert max(len(L)-k for _,_,_,_,k,L,_,_ in rows) == 11
    print('PASS failing classes by witness size and total marks', sorted(count.items()))
    record('gaps.json',rows)
if __name__=='__main__':scan()
