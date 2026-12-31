"""Eliminate the fixed endpoint 1/2 using two exact minors."""
import limit
from endpoint137 import tests, mons, exact, W
from flint import fmpz_poly as Poly, fmpz_mat
from pathlib import Path
import json

data = Path(__file__).resolve().parents[1]/'data'
columns = [(i,j) for i,j in mons(9) if i < 8]
deletions = [(52,53,54),(46,47,50)]


def matrix():
    rows = []
    for name,f in tests():
        d = max(i+j for _,_,_,_,i,j in f.to_dict())
        scale = f.degrees()[2]
        base = {}
        for (_,_,i,j,k,l),c in f.to_dict().items():
            p = base.setdefault((k,l),Poly([]))
            p[j] += c*2**(scale-i)
        for a,b in mons(9-d):
            assert all(not p for (k,l),p in base.items() if k+a>=8)
            rows.append([base.get((i-a,j-b),Poly([])) for i,j in columns])
    assert len(rows)==55 and len(columns)==52
    return rows


def interpolate(rows, expected):
    bound = sum(max(q.degree() for q in row) for row in rows)
    assert bound == expected
    f,g = Poly([]),Poly([1])
    for i in range(bound+2):
        a = (i+1)//2*(-1)**(i%2)
        val = fmpz_mat([[q(a) for q in row] for row in rows]).det()
        if val != f(a):
            c,rem = divmod(val-f(a),g(a))
            assert not rem and i <= bound
            f += c*g
        g *= Poly([-a,1])
    assert f
    return exact(f,f.content())


def exceptional(rows):
    from fractions import Fraction as F
    u,v,X,Y = F(1,2),F(-1,3),F(-8,5),F(12,5)
    assert 2*u+1+(1+u*u)*X == 4+(2*v-1)*Y == 0
    vector = [(-8)**i*12**j*5**(9-i-j) for i,j in columns]
    for row in rows:
        p = sum(q*c for q,c in zip(row,vector))
        assert not p % Poly([1,3])
    print('The spurious evaluation at -1/3 lies in the right kernel.')


if __name__=='__main__':
    rows = matrix()
    exceptional(rows)
    s = Poly([0,1])
    H = []
    for i,drop in enumerate(deletions):
        b = [804,793][i]
        f = interpolate([row for k,row in enumerate(rows) if k not in drop], b)
        assert f.degree()==[392,389][i]
        assert list(map(int,f.coeffs()))==json.loads((data/f'half_{i}.json').read_text('ascii'))
        H.append(f)
        print('Deleted rows',drop,'bound',b,'degree',f.degree(),'all coefficients agree.',flush=True)
    target = W(s)**4*s**4*(s*s+1)**6*(2*s-1)*(3*s+1)
    assert H[0].gcd(H[1]) == target and target.degree()==62
    print('Primitive gcd degree 62, with simple factor 3v+1.')
