"""Check the three auxiliary equalities for the four orders."""
from certificate import V, MON, VAL
from collections import Counter
from pathlib import Path

w='ALBNCOFNKGO'
p='111001122211222'
h='HIJM'
q = {
     0:(0,0,0,0,1,0,-1,-1,1,0),
     3:(0,1,-1,-1,0,1,-1,-1,0,1),
     1:(0,0,1,-1,0,0,0,0,-1,1),
     2:(-1,0,0,1,0,0,0,0,0,0),
     5:(0,1,-1,0,-1,1,0,0,0,0),
     8:(0,0,1,0,0,0,0,0,0,0),
     9:(-1,0,2,0,1,0,-1,-1,0,1),
}
q[10]=q[5]
def dot(c,v):
    return sum(x*y for x,y in zip(c,v))

def auxiliary():
    assert set(h)=={s for s,d in zip(V,p) if w.count(s)<int(d)}
    assert len(q)==8 and len(set(q.values()))==7
    R={}
    for j,c in q.items():
        v=V[w[j]]
        assert all(dot(c,VAL[s])==0 for s in h)
        for k in range(4):
            assert not dot(c,[(i==k)*v[l]+(l==k)*v[i] for i,l in MON])
        R[j]=Counter({tuple(sorted((i,j))):(-1)**(i+(i>j))*dot(c,VAL[s]) for i,s in enumerate(w)})
    assert R[0]==Counter({(0,4):1,(0,2):-1,(0,6):-1,(0,9):-1})
    assert R[3]==Counter({(1,3):2,(3,4):1,(3,6):-1,(3,9):-2})
    T=Counter()
    for j in [1,2,9,10]: T.update(R[j])
    for j in [5,8]: T.subtract(R[j])
    assert T==Counter({(2,6):1,(0,2):-1,(0,9):-1,(4,9):-1})

def check(words):
    swap=str.maketrans('KLMN','LKNM')
    rev=w[0]+w[:0:-1]
    assert len(words)==4 and {v.upper() for v in words}=={w,rev,w.translate(swap),rev.translate(swap)}
    auxiliary()
    print('Verified four normalized words, eight evaluations of seven distinct singular quadrics, three equalities.')

if __name__=='__main__':
    check([z for s,z in map(str.split,(Path(__file__).resolve().parents[1]/'data/survivors.txt').read_text().splitlines()) if s==p])
