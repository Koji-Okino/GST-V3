"""Check (40) on a disjoint rational grid and (41) by an integer determinant."""
import json
import sys
from math import gcd
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "code"))
import limit
from flint import fmpz, fmpz_mat, fmpz_poly, nmod_poly
from endpoint137 import tests


def monomials(d):
    return [(i, n-i) for n in range(d+1) for i in range(n+1)]


COLS = monomials(9)


def grid():
    for b in range(2, 40):
        for a in range(1, b):
            if gcd(a, b) == 1:
                yield a, b
                yield -a, b


def build(rows, fixed):
    # Reuse the 26 polynomials, constructing the coefficient blocks here.
    blocks, labels, degrees = [], [], []
    for name, poly in rows:
        deg = int(poly.degrees()[3])
        D = max(i+j for _, _, _, _, i, j in poly.to_dict())
        terms = {}
        for (_, _, i, j, k, l), c in poly.to_dict().items():
            w = terms.setdefault((k,l), [0]*(deg+1))
            w[j] += c*fixed**i
        powers = monomials(9-D)
        labels.extend((name, i, j) for i,j in powers)
        degrees.extend([deg]*len(powers))
        blocks.append((terms, powers, deg))
    assert len(labels) == len(COLS) == 55 and sum(degrees) == 852
    return blocks, labels, degrees


def specialize(blocks, a, b):
    mat = []
    for terms, powers, degree in blocks:
        # Multiply a whole row by b^degree to evaluate it at v = a/b.
        mon = [fmpz(a)**j * b**(degree-j) for j in range(degree+1)]
        values = {key:sum(c*z for c,z in zip(row,mon) if c) for key,row in terms.items()}
        for i,j in powers:
            mat.append([values.get((k-i,l-j),0) for k,l in COLS])
    return mat


def exception(mat, labels, degrees):
    drop = [i for i,(name,_,_) in enumerate(labels) if name in ('0125*','0135','0145*')]
    assert drop == [46,47,50]
    keep = [j for j,(_,k) in enumerate(COLS) if k < 8]
    assert len(keep) == 52
    assert all(not row[j] for row in mat for j in range(55) if j not in keep)
    minor = [[row[j] for j in keep] for i,row in enumerate(mat) if i not in drop]
    determinant = fmpz_mat(minor).det()
    assert determinant
    exp = sum(d for i,d in enumerate(degrees) if i not in drop)
    print('52 by 52 integer determinant nonzero, scaling factor 2^'+str(exp))
    for p, target in [(1000003,894471),(1000033,614447)]:
        assert fmpz(p).is_prime()
        val = int(determinant % p)*pow(2,-exp,p) % p
        assert val == target
        print('det B0(2) mod', p, '=', val)


def check_gcd(polys):
    s = fmpz_poly([0,1])
    L = fmpz_poly([-8,28,-44,37,-13,-3,7])
    omega = s*(s+1)*(2*s-1)*(s*s+1)*L
    g = omega**4 * s**5 * (s*s+1) * (2*s-1)
    assert g.degree()==52 and g.content()==1
    p = 1000000007
    assert fmpz(p).is_prime()
    cofactors = []
    for f in polys:
        q,r = divmod(f,g)
        assert not r and g*q == f and q.degree()==330
        qm = nmod_poly([int(x % p) for x in q.coeffs()],p)
        assert qm.degree()==q.degree()
        cofactors.append(qm)
    a,b = cofactors
    d,x,y = a.xgcd(b)
    assert d==a*x+b*y and d==nmod_poly([1],p)
    print('Primitive divisor degree 52, cofactor degrees 330 and 330.')
    print('Degrees preserved and Bezout identity verified modulo',p)


def main():
    polys = [fmpz_poly(c) for c in json.loads((ROOT/'data/slices137.json').read_text('ascii'))]
    assert len(polys)==2 and all(f.degree()==382 for f in polys)
    check_gcd(polys)
    rows = list(tests())
    assert len(rows)==26
    nodes = list(grid())[:417]
    assert len(nodes) == len(set(nodes)) == 417 and (1,2) in nodes
    assert all(0<abs(a)<b and gcd(a,b)==1 for a,b in nodes)
    for u,f in zip((2,3),polys):
        blocks,labels,degrees = build(rows,u)
        coeff = list(f.coeffs())
        for a,b in nodes:
            mat = specialize(blocks,a,b)
            if (u,a,b)==(2,1,2):
                exception(mat,labels,degrees)
            rhs = sum(c*a**j*b**(852-j) for j,c in enumerate(coeff) if c)
            assert fmpz_mat(mat).det() == rhs, (u,a,b)
        print('u =',u,'exact determinant matches on',len(nodes),'nonintegral nodes.',flush=True)
    print('Both slice identities hold by the degree bound 416.')


if __name__ == '__main__':
    main()
