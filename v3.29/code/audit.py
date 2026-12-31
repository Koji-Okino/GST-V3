"""Audit all upper denominators, score totals and solver outputs."""
import csv
from spectrum import *
from routes import word,lift
from export import cases
from query import query

def audit():
    with (ROOT/'results/upper.csv').open() as f:
        rows=[list(map(int,r)) for r in list(csv.reader(f))[1:]]
    assert len(rows)==89 and {(r[0],r[1]) for r in rows}=={e for e in pairs if kind(*e)=='N'}
    for u,v,n,o,a,b,c,w,e,z,k in rows:
        lengths=list(map(len,paths(u,v)))
        counts=[sum(t>=h for t in lengths) for h in set(lengths)]
        assert sum(t*(t+1)//2 for t in counts)==n==a+b+c+k
        assert sum(t*t for t in counts)==o and a+2*b+3*c==w
        if k:assert u==571 and v in ends+(530,) and z<=39
        else:assert z<=10
    assert [sum(r[i] for r in rows) for i in (2,3,7,8,10)]==[639158,1270438,799554,6112835,2547]
    print('PASS 89 interval denominators and certificate totals')
    ex=load('results/cuts.json')
    logs=(ROOT/'results/v326.log').read_text().splitlines()
    assert len(logs)==len(ex['examples'])==260 and ex['total_moves']==150540
    for line,(name,obj,_) in zip(logs,cases(),strict=True):
        filename,s=line.split(' ',1)
        r=json.loads(s)
        K,d=ex['examples'][name]
        assert filename==name and r['retained']==[6] and r['inversions']==K
        assert r['distance']==K+r['crossings']+r['retained_moves']==d
    main=load('examples/universal.json')
    moves=load('results/moves.json')
    assert len(moves)==575
    for side in (0,1):
        seq=word(main,side)
        for op in (moves if not side else reversed(moves)):
            if type(op)==int:
                assert 0<=op<len(seq)-1 and seq[op][0]!=seq[op+1][0]
                seq[op],seq[op+1]=seq[op+1],seq[op]
            else:
                k,n=op
                assert 0<=k<=len(seq)-n and 2<=n<=4
                block=seq[k:k+n]
                assert all(x[0]==6 for x in block) and all(x[2]==y[1] for x,y in zip(block,block[1:]))
                alt=default[(block[0][1],)+tuple(x[2] for x in block)]
                assert len(alt)==n+1
                seq[k:k+n]=[(6,x,y) for x,y in zip(alt,alt[1:])]
        assert seq==word(main,1-side)
    print('PASS 260 v3.26 distances and the 575 moves in both directions')
    for w,b,n in [('000000',41,252),('000100',41,504),('000010',40,516),('000002',42,60),('100002',43,60)]:
        g,_,s=query(w)
        assert g==b and s.count(b)==n
    for w,gap in [('000000',39),('000002',42)]:
        _,paths0,s=query(w)
        j=next(i for i,t in enumerate(paths0) if t[:3]==(497,2,138))
        assert s[j]==gap
    print('PASS example queries')
if __name__=='__main__':audit()
