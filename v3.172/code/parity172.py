"""Degree 32, graph III. Divisor identities and the parity obstruction."""
import limit
from collections import Counter
from itertools import combinations, product

V = set(range(1, 6))
T = (1, 2, 3)
pairs = list(combinations(T, 2))
edge = lambda i, j: 10*min(i, j)+max(i, j)
e = Counter({12:2, 13:2})
r = Counter(i for p in e.elements() for i in divmod(p, 10))
w = {edge(i,j): 5+(r[i]+r[j]-e[edge(i,j)])//2 for i,j in combinations(sorted(V),2)}
assert w == {12:7,13:7,14:7,15:7,23:7,24:6,25:6,34:6,35:6,45:5}

def difference(i,j):
    # Symbols above 100 denote the residual factors, one symbol per pair.
    u=edge(i,j)
    p=Counter(V-{i,j})+Counter([u])
    p.update(edge(k,l) for k,l in combinations(sorted(V-{i,j}),2))
    if e[u]:
        p[100+u]=1
    return p

def A(i):
    j,k=sorted(set(T)-{i})
    return Counter([j,k,edge(j,k)])

H=Counter([4,5,14,15,24,25,34,35])
for i in T:
    assert difference(i,4)+difference(i,5)==H+A(i)+A(i)
for i,j in pairs:
    k,=set(T)-{i,j}
    u=edge(i,j)
    d=w[edge(i,4)]+w[edge(j,5)]
    assert d==w[edge(j,4)]+w[edge(i,5)]==12+e[u]//2
    removed=Counter([4,5,edge(k,4),edge(k,5)])+A(i)+A(j)
    rem=Counter({u:2,45:2})
    if e[u]:
        rem[100+u]=1
    assert difference(i,j)+difference(4,5)==removed+rem

feasible=[]
for p in product(range(8),repeat=3):
    f=[sum(t if k not in ij else 7-t for t,ij in zip(p,pairs)) for k in range(4)]
    if max(f)<=11:
        assert sorted(f)==[9,11,11,11]
        if f[0]==9:
            feasible.append(p)
assert feasible==[(3,3,3)]
totals=[]
for (i,j),p in zip(pairs,feasible[0]):
    u=edge(i,j)
    d=w[edge(i,4)]+w[edge(j,5)]
    choices=[(q,v) for q in range(e[u]+1) for v in range(w[45]+1) if 2*p+q+2*v==d]
    assert choices==[(e[u]//2,3)]
    totals.append(choices[0][1])
assert sum(totals)==9
masks=[tuple(int(s[i-1]!=s[j-1]) for i,j in pairs) for s in product((1,-1),repeat=3)]
assert all(sum(mask)%2==0 for mask in masks)
assert not any(tuple(map(sum,zip(*rows)))==tuple(totals) for rows in product(set(masks),repeat=5))
print('III n=32: divisor identities and forced counts 9 11 11 11 verified')
print('Negative degrees at P45',*totals,'sum',sum(totals),'impossible')
