"""Cross-check the interval census, constructive routes and comparison logs."""
from base import *
from export import process
from witness import word
import csv

def replay(obj,r):
    rules=book({int(k):d for k,d in obj['digits'].items()})
    W=word(obj,0)
    inv=cross=local=0
    for op in r['moves']:
        if isinstance(op,int):
            k=op
            assert 0<=k<len(W)-1 and W[k][0]!=W[k+1][0]
            if 6 in (W[k][0],W[k+1][0]):cross+=1
            else:inv+=1
            W[k],W[k+1]=W[k+1],W[k]
        else:
            k,n=op
            assert 2<=n<=4 and 0<=k<=len(W)-n
            b=W[k:k+n]
            assert all(x[0]==6 for x in b)
            assert all(x[2]==y[1] for x,y in zip(b,b[1:]))
            t=rules[(b[0][1],)+tuple(x[2] for x in b)]
            W[k:k+n]=[(6,x,y) for x,y in zip(t,t[1:])]
            local+=1
    assert W==word(obj,1) and inv==r['K'] and inv+cross+local==r['d']

def compare(name,ref):
    lines=(ROOT/'results'/name).read_text().splitlines()
    assert len(lines)==len(ref)
    for key,line in zip(sorted(ref),lines,strict=True):
        f,s=line.split(' ',1)
        a=json.loads(s)
        K,L,d=ref[key]
        assert f==key and a['retained']==[6]
        assert a['distance']==d and a['inversions']==K
        assert a['crossings']+a['retained_moves']+K==d

def audit():
    with (ROOT/'results/upper.csv').open() as f:
        table=[list(map(int,r)) for r in list(csv.reader(f))[1:]]
    A={(r[0],r[1]):r for r in table if r[2]==0}
    assert set(A)=={e for e in pairs if kind(*e)=='N'} and len(A)==89
    assert len(table)==98 and len(set(tuple(r[:3]) for r in table))==98
    mask={530,497,489,479,443}
    for u,v,m,n,ordered,a,b,c,t,z,peak,ext in table:
        assert a+b+c==n and a+2*b+3*c==t
        if m in (0,1):
            H=[len(x)-1 for x in paths(u,v)]
            counts=[sum(i>=h for i in H) for h in set(H)]
            assert sum(k*(k+1)//2 for k in counts)==n and sum(k*k for k in counts)==ordered
        if m==0:
            assert ext==({497:4,489:10,479:18,443:28}.get(v,0) if u==571 else 0)
            assert peak<=(43 if ext else 42 if u==571 and v==530 else 10)
        elif m==1:assert u==571 and v in mask and peak<=41 and a==n
        else:assert m==2 and n==6*A[u,v][-1] and peak<=42 and a==n
    assert [sum(r[i] for r in A.values()) for i in (3,4,5,6,7)]==[639158,1270438,617551,21539,68]
    assert [sum(r[i] for r in table) for i in (8,9)]==[1050783,7696557]
    assert sum(r[3] for r in table if r[2]==1)==389590
    assert sum(r[3] for r in table if r[2]==2)==360
    print('PASS census 98 rows and all per-interval denominators')
    compare('v326_all.log',process())
    examples=load('results/witness.json')['examples']
    assert sorted(examples)==['gap35','gap41','gap42','gap43']
    for key,r in examples.items():
        replay(load('examples/'+key+'.json'),r)
    compare('v326.log',{k+'.json':(r['K'],r['L'],r['d']) for k,r in examples.items()})
    print('PASS 780 family comparisons, four examples and 2,126 stored moves')
if __name__=='__main__':audit()
