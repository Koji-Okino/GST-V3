"""Compare every ordered common row and triangle, including unused tests."""
import limit
from collections import Counter
from check125 import orders, rows
from audit125 import reconstruct, lin

def key(x):
    if type(x) is not tuple:
        return x
    return x[1] if x[0] == 'v' else frozenset(x)

def convert(row):
    out = {key(k): v for k, v in row.items()}
    assert len(out)==len(row)
    return out

totals = Counter()
for _,w,d in orders:
    S,E,W,T,(n0,n1,n2) = rows(w,d)
    A,B,C,U = reconstruct(w,d)
    for label,old,new in [('strict',S,A), ('equal',E,B), ('weak',W,C)]:
        assert list(map(convert, old)) == new
        totals[label] += len(new)
    assert len(T)==len(U)
    for j,(pair,(kind,X,Y,Z)) in enumerate(zip(T,U)):
        assert kind==('real' if j<n0 else 'linear' if j<n1 else 'nonreal' if j<n2 else 'mixed')
        scale=1 if j<n1 else 2
        assert list(map(convert, pair)) == [lin(t, (-1,X), {'2':scale}) for t in (Y,Z)]
        totals[kind]+=1
print("Matched all ordered rows and triangles for", len(orders), "inputs.")
print("Common rows", *(totals[k] for k in ('strict','equal','weak')))
print("Triangles", *(totals[k] for k in ('real','linear','nonreal','mixed')))
