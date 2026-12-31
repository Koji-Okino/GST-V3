"""Polynomial certificates for determinant orders at the two infinities."""
import limit
import json
from pathlib import Path
from math import comb
from functools import reduce
from endpoint137 import mons, tests
from flint import fmpz_poly as Poly

root=Path(__file__).resolve().parents[1]
widths=((16,8,8,2,1,1),(16,8,8,1,1))
pi=[0,0,0,0,0,0,0,1,2,9]
columns=mons(9)
zero=Poly([])


def expand(f,axis):
    # (X-2s^2-s)/s^3, collecting the coefficient of each term first.
    terms={}
    for (_,_,i,j,k,l),c in f.to_dict().items():
        if axis:
            i,j,k,l=j,i,l,k
        for h in range(k+1):
            for t in range(k-h+1):
                key=(i-k-2*h-t,j,h,l)
                terms[key]=terms.get(key,0)+c*comb(k,h)*comb(k-h,t)*(-2)**(k-h-t)*(-1)**t
    return [(i,j,h,l,c) for (i,j,h,l),c in terms.items() if c]


def jets(polys,axis):
    depth=len(widths[axis])
    layers=[[] for _ in range(depth)]
    highs=[]
    for name,f in polys:
        d=max(k+l for _,_,_,_,k,l in f.to_dict())
        base=expand(f,axis)
        for a,b in mons(9-d):
            if axis:
                a,b=b,a
            high=max(i-3*a+pi[h+a] for i,j,h,l,c in base)
            highs.append(high)
            rows=[[Poly([]) for m in columns] for layer in layers]
            for i,j,h,l,c in base:
                r=high-(i-3*a+pi[h+a])
                if r < depth:
                    rows[r][columns.index((h+a,l+b))][j]=c
            for layer,line in zip(layers,rows):
                layer.append(line)
    assert len(highs)==55 and sum(highs)==-63
    assert sum(3*i-pi[i] for i,j in columns)==479
    return layers


def normalize(rows):
    # Remove only a common nonzero polynomial in the OTHER parameter.
    g=reduce(lambda a,b:a.gcd(b),(c for row in rows for c in row if c))
    if g==1:
        return rows
    out=[]
    for row in rows:
        new=[]
        for x in row:
            if not x:
                new.append(zero)
            else:
                q,r=divmod(x,g)
                assert not r
                new.append(q)
        out.append(new)
    return out


def verify(axis,polys):
    layers=jets(polys,axis)
    for k,size in enumerate(widths[axis]):
        path=root/'data'/f'syzygy{axis}_{k}.json'
        raw=json.loads(path.read_text('ascii'))
        assert len(raw)==size
        pivots=[]
        new=[]
        for pivot,items in raw:
            row={int(i):Poly(a) for i,a in items.items()}
            assert all(0<=i<55 for i in row) and row[pivot]
            assert all(not row.get(i) for i in pivots)
            pivots.append(pivot)
            # Apply each relation simultaneously to the available coefficients.
            product=[[sum((w*B[i][j] for i,w in row.items() if B[i][j]),zero)
                      for j in range(55)] for B in layers]
            assert not any(product[0])
            if len(layers)>1:
                new.append(normalize(product[1:]))
        layers=[[line for i,line in enumerate(B) if i not in pivots]+
                [r[d] for r in new] for d,B in enumerate(layers[:-1])]
        print('uv'[axis],'stage',k+1,'vanishing rows',size,flush=True)
    bound=416-sum(widths[axis])
    assert bound==(380,382)[axis]
    print('uv'[axis],'degree bound',bound,'after all factors',bound-56)


if __name__=='__main__':
    polynomials=list(tests())
    for axis in range(2):
        verify(axis,polynomials)
