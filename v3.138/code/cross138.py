"""Compare all five univariate tables over a second prime.

The common input is the 26 symbolic polynomials of endpoint137.tests.
Specialize at the fixed parameter first. Compute determinants without row
scalings. At infinity use homogeneous substitution followed by block ranks.
"""
import limit
from pathlib import Path
import json
from flint import nmod_mat, nmod_poly, fmpz
from endpoint137 import tests

DATA = Path(__file__).resolve().parents[1] / 'data'
P = 1000033
assert fmpz(P).is_prime()
T = nmod_poly([0,1], P)
ZERO = T*0
OFFSET = 1000


def powers(n):
    return [(k,d-k) for d in range(n+1) for k in range(d+1)]


COLS = powers(9)
assert len(COLS) == 55


def read(name):
    return json.loads((DATA / (name+'.json')).read_text('ascii'))


def reduction(coeff):
    return nmod_poly([c % P for c in coeff], P)


def specialize(inputs, variable, a):
    """Use the canonical columns X^i Y^j. The variable is the free axis."""
    fixed = 'vu'[variable]
    rows = []
    for _,f in inputs:
        d = max(i+j for (_,_,_,_,i,j) in f.to_dict())
        base = {}
        for e,c in f.subs({fixed:a}).terms():
            assert e[3-variable] == 0
            entry = base.setdefault(tuple(e[-2:]), nmod_poly([],P))
            entry[e[2+variable]] = int(c % P)
        for shift in powers(9-d):
            rows.append((base,shift))
    assert len(rows) == 55
    return rows


def matrix(rows):
    return [[base.get((i-a,j-b),ZERO) for i,j in COLS]
            for base,(a,b) in rows]


def values(rows,a):
    return [[int(q(a)) for q in row] for row in rows]


def check_slice(rows,stored):
    M = matrix(rows)
    for x in range(OFFSET,OFFSET+417):
        assert nmod_mat(values(M,x),P).det() == stored(x)


def shifted(base,variable):
    """Horner composition with (Z - 2 T^2 - T)/T^3 after clearing T^27."""
    w = -2*T*T-T
    result = {}
    for j in range(10):
        coeff = [ZERO]
        for i in range(9,-1,-1):
            coeff = [c*w+prev for c,prev in zip(coeff+[ZERO],[ZERO]+coeff)]
            key = (i,j) if variable==0 else (j,i)
            coeff[0] += base.get(key,ZERO) * T**(27-3*i)
        for i,c in enumerate(coeff):
            if c:
                result[i,j] = c
    return result


def toeplitz(rows,variable):
    # The other parameter is fixed at 2. Each diagonal block uses the
    # row-normalized coefficients in descending order of the free parameter.
    target = [[16,24,32,34,35,36,36],[16,24,32,33,34,34]][variable]
    blocks = [[[0]*55 for _ in rows] for _ in target]
    penalty = [0,0,0,0,0,0,0,1,2,9]
    maximum_sum = 0
    for idx,(base,shift) in enumerate(rows):
        a,b = (shift[variable],shift[1-variable])
        if (a,b) == (0,0):
            terms = shifted(base,variable)
        offsets = {(i+a,j+b):penalty[i+a]-3*a-27 for i,j in terms}
        h = max(c.degree()+offsets[i+a,j+b] for (i,j),c in terms.items())
        maximum_sum += h
        for (i,j),c in terms.items():
            col = COLS.index((i+a,j+b))
            deg = h-offsets[i+a,j+b]
            for k,block in enumerate(blocks):
                if deg >= k:
                    block[idx][col] = int(c[deg-k])
    assert maximum_sum == -63
    nullities = []
    for n in range(1,len(blocks)+1):
        full = [[x for j in range(n) for x in
                 (blocks[i-j][r] if i >= j else [0]*55)]
                for i in range(n) for r in range(55)]
        nullities.append(55*n-nmod_mat(full,P).rank())
    assert nullities == target, nullities
    print('uv'[variable], 'at infinity, other parameter 2, block nullities', *nullities)


def halves(inputs):
    M = matrix(specialize(inputs,1,(P+1)//2))
    assert all(not q for row in M for (i,j),q in zip(COLS,row) if i>=8)
    rows = [[q for (i,j),q in zip(COLS,row) if i<8] for row in M]
    polys = [reduction(read('half_'+str(i))) for i in range(2)]
    assert [f.degree() for f in polys] == [392,389]
    ratios = [None,None]
    drops = ((52,53,54),(46,47,50))
    bounds = [sum(max(q.degree() for q in row) for k,row in enumerate(rows)
                  if k not in drop) for drop in drops]
    assert bounds == [804,793]
    for j in range(max(bounds)+1):
        x = OFFSET+j
        mat = values(rows,x)
        for h,drop in enumerate(drops):
            if j > bounds[h]:
                continue
            D = int(nmod_mat([line for k,line in enumerate(mat) if k not in drop],P).det())
            y = int(polys[h](x))
            if y and ratios[h] is None:
                ratios[h] = D*pow(y,-1,P) % P
            if y:
                assert ratios[h] and D == y*ratios[h] % P
            else:
                assert D == 0
    assert all(ratios)
    print('Half minors, 805 and 794 nodes, unscaled determinant / primitive slice', *ratios)
    return polys


def main():
    inputs = list(tests())
    assert len(inputs)==26
    print('Prime',P,'first evaluation node',OFFSET)
    polys = [reduction(c) for c in read('slices137')+[read('horizontal138')]]
    assert [f.degree() for f in polys]==[382,382,380]
    for (variable,fixed),f in zip(((1,2),(1,3),(0,2)),polys):
        rows = specialize(inputs,variable,fixed)
        check_slice(rows,f)
        print('vu'[variable],'fixed at',fixed,'degree',f.degree(),'417 nodes verified.')
        if fixed==2:
            toeplitz(rows,variable)
    halves_list = halves(inputs)
    L = nmod_poly([-8,28,-44,37,-13,-3,7],P)
    omega = T*(T+1)*(2*T-1)*(T*T+1)*L
    B = omega**4*T**5*(T*T+1)*(2*T-1)
    C = B*(T-2)*(T*T-2)*(3*T-4)
    H = omega**4*T**4*(T*T+1)**6*(2*T-1)*(3*T+1)
    for f,g,h in ((polys[0],polys[1],B),(polys[0],polys[2],C),(*halves_list,H)):
        assert f.gcd(g)*int(h.leading_coefficient())==h
    print('Monic gcds verified, degrees',B.degree(),C.degree(),H.degree())


if __name__=='__main__':
    main()
