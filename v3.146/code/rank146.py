"""Label geometry and exact comparison of both rank tests."""
import limit
from flint import fmpq_poly as Poly, fmpq_mat as Mat
from itertools import combinations
from math import prod

P = [[int(i == j)+int(h == 0) for j in range(3)]+[h]
     for h in (0, -1, 1) for i in range(3)]
L = Mat([[-3,1,1,1],[3,-1,-1,1],[0,0,1,0],[0,1,0,0]])
B = [[-4,4,1,1],[0,0,1,2],[0,0,2,1],[-4,2,0,0],[0,-2,0,1],
     [0,-2,1,0],[-2,4,0,0],[2,0,0,1],[2,0,1,0]]
assert L.det() and Mat(P)*L.transpose() == Mat(B)
assert all(sum(not row[i] for row in B)==4 for i in range(4))
sets = list(combinations(range(9),5))
assert len(sets)==126 and all(Mat([P[i] for i in I]).rank()==4 for I in sets)
planes = [I for I in combinations(range(9),4) if Mat([P[i] for i in I]).rank()==3]
assert len(planes)==15 and all(any(a not in I for I in planes) for a in range(9))
print('Label checks: 126 five-sets, 15 coplanar quadruples and 9 omissions.')
print('Change of basis determinant', L.det(), 'and 36 label entries verified.')

t = Poly([0,1])
one = Poly([1])
def fullcolumn(G,C):
    out = []
    for p,f in zip(P,C,strict=True):
        j = next(k for k,h in enumerate(p) if h)
        for l in range(4):
            if j == l:
                continue
            y = (p[j]*G[l]-p[l]*G[j])%f
            out.extend((y[0],y[1]))
    return out

def test(k):
    C = [(t-i)**2+i**k+1 for i in range(1,10)]
    assert all(c[1]**2 < 4*c[0] for c in C)
    assert all(c.gcd(d)==1 for c,d in combinations(C,2))
    D = [prod(c for c,row in zip(C,B,strict=True) if not row[j]) for j in range(4)]
    U = [d.xgcd(C[0])[1] for d in D]
    assert all((d*u)%C[0]==one for d,u in zip(D,U,strict=True))
    def testcolumn(g):
        H = [d*((u*g*B[0][j])%C[0]) for j,(d,u) in enumerate(zip(D,U,strict=True))]
        assert all((h-B[0][j]*g)%C[0]==0 for j,h in enumerate(H))
        out = []
        for i,row in enumerate(B[1:],1):
            j,l = [a for a,c in enumerate(row) if c]
            assert all(not H[a]%C[i] for a,c in enumerate(row) if not c)
            y = (row[l]*H[j]-row[j]*H[l])%C[i]
            out.extend((y[0],y[1]))
        return out
    M = Mat([testcolumn(f) for f in (one,t)]).transpose()
    large = Mat([fullcolumn([t**m*int(i==j) for i in range(4)],C)
                 for j in range(4) for m in range(10)]).transpose()
    assert (large.nrows(),large.ncols(),large.rank())==(54,40,40)
    assert (M.nrows(),M.ncols(),M.rank())==(16,2,2)
    minors = [M[i,0]*M[j,1]-M[i,1]*M[j,0] for i,j in combinations(range(16),2)]
    assert len(minors)==120 and any(minors)
    print('k =',k,'full rank 40, reduced rank 2, nonzero minors',sum(bool(x) for x in minors))

for k in (1,3):
    test(k)
