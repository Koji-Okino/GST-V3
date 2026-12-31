"""Reconstruct the 25 bilinear identities via the chart rows of v3.121."""
import crosscheck121 as c
from collections import Counter
from itertools import product

def verify(w,d,weights):
    q,r=d
    marks=[i for i,k in enumerate(w.upper()) if k not in d]
    hidden=[k for k in c.quadratic if k not in w.upper()]
    labels=marks+hidden+['total']
    A,E,V=c.axis(w,d,q,r,labels)
    B,F,W=c.axis(w,d,r,q,labels)
    def tidy(v):
        return {(t,z,0 if t==1 else s,j) for t,z,s,j in v}
    assert tidy(V)==tidy(W)
    def outer(a,b,k=1):
        return Counter({(i,j):k*x*y for i,x in enumerate(a) if x for j,y in enumerate(b) if y})
    units=[tuple(int(a==b) for a in labels) for b in labels]
    def square(a,k=1,constant=0):
        out=outer(a,a,k)
        out[0,0]+=constant
        return out
    positive=[outer(a,b) for a in A for b in B]
    weak=[]
    zero=[outer(a,b) for a in E for b in units]+[outer(a,b) for b in F for a in units]
    for a in units[1:len(marks)]:zero.append(square(a,1,-1))
    for a in units[len(marks):-1]:
        weak.append(square(a,-1))
        positive.append(square(a,1,-4))
    for t,z,s,j in V:
        if t==1:zero.append(square(z,1,-1))
        else:weak.append(square(z,-s))
    rows=positive+weak+zero
    tot=Counter()
    assert weights and 0<=weights[0][0]<len(positive)
    prev=-1
    for i,k in weights:
        assert type(i)==type(k)==int and prev<i<len(rows) and k
        assert i>=len(positive)+len(weak) or k>0
        for u,v in rows[i].items():tot[u]+=k*v
        prev=i
    assert not any(tot.values())

if __name__=='__main__':
    records=c.get('pairs123')
    assert len(records)==25
    for i,w,d,z in records: verify(w,d,z)
    print('Sparse bilinear reconstruction:',len(records),'identities checked.')
