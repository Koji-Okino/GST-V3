"""Build the p=q matrix and check the two stored minors and their primitive gcd."""
import limit
import json
from pathlib import Path
from flint import fmpz, fmpz_poly as Poly, fmpz_mat
import direction126 as D
from direction126 import z, s as P, w as W, r
DATA = Path(__file__).resolve().parents[1]/'data'
B = 1+z*W-P
X = W*W+4-4*P
Y = (W-P)**2-4*z*(W-P)+4*B
K = (W+1)*P-(W*W+4)*z
ell = K+2*P-4*W+8*z
goal = P*z*B*X*Y*K*ell*(z*z-B)*(B-2*z+1)
powers = [11,14,15,15,16,17,14,15,16,11,14,15]
w = Poly([0,1])
factors = [w,w-1,w-2,w+2,w+5,3*w+7,w*w+4,3*w*w-1,w**4-4*w*w+16,
           w**8-56*w**7-184*w**6-128*w**4+1536*w**3+512*w**2-4096]
orders = [2,12,30,31,1,2,114,1,1,1]

def tests():
    # In the uncompressed polynomials the second generator denotes d, not P.
    d = P
    u,v = z+d,z-d
    x,y = W-2*v,W-2*u
    p = 1+z*W-u*v
    for lhs,rhs in [(u*v,B),(x*y,X),((x-p)*(y-p),Y),
                    ((1+u*u)*x+(1-2*u)*p,K),((u-1)*(v-1),B-2*z+1)]:
        assert lhs == rhs.compose(z,p,W,r)
    old = D.directions
    try:
        D.directions = lambda key: (u,v,x,p,y,p)
        raw = D.construct('equal_p')
    finally:
        D.directions = old
    out = []
    for i,t in enumerate(raw):
        assert {int(m[1])%2 for m in t.monoms()} == {int(i>=6)}
        f = D.compress(t).compose(z,z*z-B,W,r)
        if i >= 9:
            f,rem = divmod(f,K)
            assert not rem
        assert max(int(a+b) for a,b,c,e in f.monoms()) == powers[i]
        out.append(f)
    return out

def mon(n):
    return [(i,j) for i in range(n+1) for j in range(n+1-i)]

cols = mon(18)
omit = {(0,18),(11,0),(12,0),(13,0),(13,5)} | {m for m in cols if m[0]>=14}
block = omit | {(10,0),(12,1),(13,1),(13,2),(13,3),(13,4)}
def coefficients(f):
    d = {}
    for (a,b,c,e),v in f.to_dict().items():
        assert not e and a+b<=18
        d.setdefault((int(a),int(b)),Poly())[int(c)] = v
    return d

def matrix():
    L = []
    for f,h in zip(tests(),powers):
        T = coefficients(f)
        for a,b in mon(18-h):
            L.append([T.get((i-a,j-b),Poly()) for i,j in cols])
    assert (len(L),len(cols),len(omit),len(block)) == (172,190,20,26)
    assert [i for i,row in enumerate(L) if any(row[j] for j,m in enumerate(cols)
                                               if m in block)] == [33,34,35,144,145,146]
    return L

def minor(L,i):
    A = [[p for p,m in zip(row,cols) if m not in omit] for row in L[2*i:2*i+170]]
    weights = json.loads((DATA/'pq_weights.json').read_text())
    assert len(A) == len(weights) == len(A[0]) == 170
    row_w = [max(f.degree()-c for f,c in zip(row,weights) if f) for row in A]
    return A,sum(row_w)+sum(weights)

def det(A,n):
    return fmpz_mat([[f(n) for f in row] for row in A]).det()

def stored(i):
    return Poly([fmpz(t) for t in json.loads((DATA/f'pq{i}.json').read_text())])

def check_gcd():
    a,b = map(stored,range(2))
    assert (a.degree(),b.degree()) == (930,935)
    C = a.gcd(b)
    g = Poly([1])
    for f,e in zip(factors,orders):
        g *= f**e
    assert g.degree()==320 and g == C//C.content()
    print('Primitive gcd degree',g.degree(),'exponents',orders)

if __name__=='__main__':
    L = matrix()
    print('Matrix 172 x 190, 26-column support on rows 33-35 and 144-146 verified.')
    for i in range(2):
        A,k = minor(L,i)
        print('Minor',i,'bound',k,'degree',stored(i).degree())
        assert k == [1103,1107][i]
        for n in [-11,7,13]:
            assert det(A,n)==stored(i)(n)
        print('Direct determinant checks at -11, 7, 13 passed.')
    check_gcd()
