"""Check the six primitive resultants on a disjoint grid of negative integers."""
import limit
from flint import fmpz, fmpz_poly
from scale147 import F4,F6,F19,Qsym,Rsym,symm,resultant,computed


def check(A,B):
    m,n=A.degrees()[0],B.degrees()[0]
    N=m*B.total_degree()+n*A.total_degree()-m*n
    Y=computed[m,n]
    assert Y.degree() <= N
    # Evaluate the symmetric inputs directly, without the interpolation table.
    def rows(poly):
        r=[{} for i in range(poly.degrees()[0]+1)]
        for (i,j,a,b,c),v in poly.to_dict().items():
            assert a==b==c==0
            r[i][j]=v
        return [fmpz_poly([d.get(k,0) for k in range(max(d,default=-1)+1)]) for d in r]
    R,S=rows(A),rows(B)
    def value(row,h):
        return fmpz_poly([f(h) for f in row])
    k,good=0,0
    ratio=None
    while good<=N:
        k-=1
        assert k>=-N-1000
        f,g=value(R,k),value(S,k)
        if f.degree()!=m or g.degree()!=n:
            continue
        z=g.resultant(f)*(-1)**(m*n)
        y=Y(k)
        if ratio is None and y:
            ratio,rem=divmod(z,y)
            assert not rem and ratio
        if ratio is None:
            assert not z
        else:
            assert z==ratio*y
        good+=1
    assert ratio
    print('s-degrees',m,n,'degree bound',N,'negative grid points',good,'skipped',-k-good)

for F in (F4,F6,F19):
    for B in (Qsym,Rsym):
        check(symm(F),B)
print('All six identities agree on disjoint determining grids.')
